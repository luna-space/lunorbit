# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""An orbit determined from ground stations' tracking (docs/guide/tracking.md): ranges, range rates and angles measured
by three stations through the air, the orbit, its drag and a station's range bias fitted to them, the residuals by
station, the result against the truth, and the tracking beside a receiver's fixes; a station's file read, and one
written."""

import math
import pathlib
import tempfile

import numpy as np

import lunorbit as lo
from lunorbit import od
from lunorbit.orbits import KeplerianOrbit

examples = pathlib.Path(__file__).resolve().parent
folder = tempfile.TemporaryDirectory()
work = pathlib.Path(folder.name)

# [stations]
# The flights' universe has two stations, each a place on the Earth with a mask; a third is added here.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")
uni.stations.append(lo.universe.Station(
    name="svalbard", body="Earth", axes="itrf", latitude=math.radians(78.23), longitude=math.radians(15.39),
    height=0.45, mask=math.radians(5.0),
))  # fmt: skip

# The truth, which the estimation does not know: another drag coefficient.
truth = uni.copy()
truth.dynamics["leo"].parameters["Cd"].value = 2.6
# [stations]

# [simulate]
# Twelve hours of a 500 km orbit, and what the stations measure of it every 10 s while it is above their masks:
# ranges to 5 m, range rates counted over 1 s to 1 mm/s, angles to a hundredth of a degree, through the air. Perth's
# ranges are all 30 m long, as a delay in its equipment would make them.
MASS = 150.0
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6878.0, eccentricity=0.001, inclination=math.radians(97.4),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
flight = lo.propagate(truth, orbit, START, END, mass=MASS)
angle = math.radians(0.01)
tracking = od.simulate_tracking(
    flight, ["kiruna", "svalbard", "perth"], lo.time.grid(START, END, step=10.0),
    sigma={"range": 5e-3, "range_rate": 1e-6, "azimuth": angle, "elevation": angle}, count=1.0,
    biases=[od.Bias("perth", "range", 0.030)], troposphere=True, seed=7,
)  # fmt: skip
print(tracking)
for station in tracking.stations:
    print(f"  {station}: {len(tracking.of(station=station, kind='range'))} ranges")
# [simulate]
assert 800 < len(tracking) < 8000 and tracking.stations == ["kiruna", "svalbard", "perth"]

# [columns]
# Measurements of your own, by columns: the epochs of reception (any scale, or text), a station and a kind for all or
# one an epoch, the values and their standard deviations [km, km/s, rad]. Two sets are joined by +.
epochs = ["2026-03-01T04:10:00 UTC", "2026-03-01T04:10:10 UTC", "2026-03-01T04:10:20 UTC"]
ranges = od.Tracking(epochs, "kiruna", "range", [1684.221, 1618.404, 1553.270], sigma=5e-3)
rates = od.Tracking(epochs, "kiruna", "range_rate", [-6.6210, -6.5491, -6.4698], sigma=1e-6, count=1.0)
mine = ranges + rates
print(mine.kind, mine.values)
# [columns]
assert len(mine) == 6 and mine.stations == ["kiruna"]

# [message]
# A station's file: a CCSDS Tracking Data Message. It carries no standard deviations, and leaves to an agreement with
# the station whether a two-way range is the whole way up and down or half of it. Its name for the station is its own.
received = od.Tracking.load(
    examples / "station_pass.tdm", two_way="whole", stations={"KIR-1": "kiruna"},
    sigma={"range": 5e-3, "range_rate": 1e-6, "azimuth": angle, "elevation": angle},
)  # fmt: skip
print(received)
# [message]
assert len(received) == 76 and received.stations == ["kiruna"]

# [save]
# The other way: tracking written as such a message, for somebody else to read. The names in it are the reader's.
mine.save(
    work / "kiruna.tdm", spacecraft="2026-001A", originator="LUNORBIT", two_way="whole", stations={"kiruna": "KIR-1"}
)
print("\n".join((work / "kiruna.tdm").read_text().splitlines()[5:22]))
# [save]
back = od.Tracking.load(work / "kiruna.tdm", two_way="whole", sigma={"range": 5e-3, "range_rate": 1e-6})
assert back.stations == ["KIR-1"] and np.allclose(back.values, mine.values, rtol=1e-14)

# [estimate]
# The first state: a few kilometres off, as an injection's or an old TLE's is. The bias of Perth's ranges is
# estimated with the orbit, from 0 with an a priori sigma of 100 m; the air's delay and bending are modelled.
first = orbit.state(truth, START) + np.array([2.0, -3.0, 1.0, 2e-3, -1e-3, 2e-3])
fit = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"],
                  biases=[od.Bias("perth", "range", sigma=0.1)], troposphere=True)
print(f"converged: {fit.converged} in {fit.iterations} iterations, {fit.measurements} measurements used, "
      f"{fit.edited} edited, rms {fit.rms:.3f}")
bias, cd = fit.biases["perth.range"], fit.columns.index("Cd")
print(f"Perth's range bias: {bias.value * 1e3:.1f} +- {bias.sigma * 1e3:.1f} m; "
      f"Cd = {fit.parameters['Cd'][0]:.4f} +- {fit.sigma[cd]:.4f}")
# [estimate]
assert fit.converged and 0.95 < fit.rms < 1.05 and abs(bias.value - 0.030) < 4.5 * bias.sigma

# [residuals]
# What is left, by station and kind: the residuals' mean and RMS, and their RMS over their sigma.
for name, s in fit.tracking.statistics.items():
    unit, factor = {"range": ("m", 1e3), "range_rate": ("mm/s", 1e6)}.get(name.split(".")[1], ("deg", 180 / math.pi))
    print(f"{name:20s} {s.measurements - s.edited:4d} of {s.measurements:4d}  mean {s.mean * factor:8.4f}  "
          f"rms {s.rms * factor:7.4f} {unit:5s} normalised {s.normalised:.2f}")
# [residuals]
assert all(0.8 < s.normalised < 1.2 for s in fit.tracking.statistics.values())

# [check]
# Against the truth, every 5 minutes: the orbit as estimated, with the bias ignored, and with the air ignored.
times = lo.time.grid(START, END, step=300.0)


def error(estimate):
    """The RMS of the position's error over the arc [m]."""
    apart = estimate.state(times)[:, :3] - flight.state(times, center="Earth")[:, :3]
    return np.sqrt((apart**2).sum(axis=1).mean()) * 1e3


ignored = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"], troposphere=True)
vacuum = od.estimate(uni, START, END, tracking, x0=first, mass=MASS, estimated=["Cd"],
                     biases=[od.Bias("perth", "range", sigma=0.1)])
for name, estimate in (("as estimated", fit), ("the bias ignored", ignored), ("the air ignored", vacuum)):
    print(f"{name:16s}: position error {error(estimate):5.2f} m RMS, residuals' rms {estimate.rms:5.2f}, "
          f"{estimate.edited} edited")
# [check]
assert error(fit) < 0.5 and error(vacuum) > 10.0 and vacuum.rms > 10.0 and ignored.edited > 50

# [fixes]
# Beside a receiver's fixes, one a minute until it fell silent after two hours: each measurement by its own sigma, and
# no first state to give.
fixes = od.simulate_fixes(truth, orbit, START, lo.time.grid(START, START + 2 * lo.HOUR, step=60.0), mass=MASS,
                          sigma_r=5e-3, velocities=False, seed=11)
both = od.estimate(uni, START, END, [fixes, tracking], mass=MASS, estimated=["Cd"],
                   biases=[od.Bias("perth", "range", sigma=0.1)], troposphere=True)
alone = od.estimate(uni, START, END, fixes, mass=MASS, estimated=["Cd"])
print(f"fixes alone {error(alone):.1f} m, with the tracking {error(both):.1f} m")
# [fixes]
assert both.converged and np.all(both.sigma[:7] <= alone.sigma[:7] * (1 + 1e-9))
