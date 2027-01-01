# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/od.md (the interface's acceptance script A10, ADR-0036): an orbit determined from
navigation fixes in a universe's dynamics. Fixes simulated in a truth universe; the fit with a drag coefficient and
empirical accelerations, its residuals and covariance; the orbit against the truth; the prediction with a consider
sigma and its OEM; the guide's run file. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/orbit_determination.py
"""

import math
import pathlib
import tempfile

import numpy as np

import lunorbit as lo
from lunorbit import od
from lunorbit.orbits import KeplerianOrbit

examples = pathlib.Path(__file__).resolve().parent

# [universes]
# The flights' universe: a field of degree 8, the Moon, the Sun and a drag whose coefficient is the parameter Cd.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")

# The truth, which the estimation does not know: Cd 2.6 in a denser atmosphere.
truth = uni.copy()
truth.dynamics["leo"].parameters[0].value = 2.6
atmosphere = truth.dynamics["leo"].forces[4].atmosphere
atmosphere.reference_density = lo.quantity("4.47e-12 kg/m^3", "kg/km^3")
atmosphere.scale_height = 52.0

# The estimation's: the universe as its file has it, with an empirical acceleration in the orbit's radial,
# along-track and cross-track axes for what its drag gets wrong.
mine = uni.copy()
leo = mine.dynamics["leo"]
for name in ("aR", "aT", "aN"):
    leo.parameters.append(lo.universe.Parameter(name=name, value=0.0))
leo.forces.append(lo.universe.Empirical(body="Earth", radial="aR", along_track="aT", cross_track="aN"))
# [universes]

# [simulate]
# A 150 kg spacecraft on a 400 km orbit; a fix every 30 s for 12 hours, 2 m of noise an axis, 1 % of them 100 m off.
MASS = 150.0
START = lo.Epoch("2026-03-01T00:00:00 UTC")
END = START + 12 * lo.HOUR
orbit = KeplerianOrbit(
    center="Earth", frame="equator", semi_major_axis=6778.0, eccentricity=0.001, inclination=math.radians(51.6),
    node=math.radians(30.0), argument_of_perigee=0.0, true_anomaly=0.0,
)  # fmt: skip
epochs = lo.time.grid(START, END, step=30.0)
fixes = od.simulate_fixes(truth, orbit, START, epochs, mass=MASS, sigma_r=2e-3, velocities=False,
                          outlier_fraction=0.01, outlier_size=0.1, seed=42)
print(f"{len(fixes)} fixes from {fixes.epochs[0]} to {fixes.epochs[-1]}")
# [simulate]
assert len(fixes) == 1441 and fixes.velocities is None

# [estimate]
# The state at the start (its first guess from the fixes, where none is given), Cd for the arc, and each empirical
# component per 90 minutes with an a priori sigma.
fit = od.estimate(mine, START, END, fixes, mass=MASS, segment_length=5400.0,
                  estimated=["Cd"] + [od.Estimated(name, per_segment=True, sigma=1e-8) for name in ("aR", "aT", "aN")])
print(f"converged {fit.converged} after {fit.iterations} iterations, {fit.edited} of {len(fixes)} fixes edited, "
      f"rms {fit.rms:.3f}")
# [estimate]
assert fit.converged and 5 <= fit.edited <= 30 and 0.9 < fit.rms < 1.1

# [read]
# The estimate by name, with its formal sigmas; the residuals of the fixes used, in the orbit's axes.
cd = fit.columns.index("Cd")
print(f"Cd = {fit.parameters['Cd'][0]:.3f} +- {fit.sigma[cd]:.3f}; aT per segment [km/s^2]:",
      np.array2string(fit.parameters["aT"], precision=1))
used = fit.residuals_rtn[fit.used]
print("residual RMS (R, T, N):", np.round(np.sqrt((used**2).mean(axis=0)) * 1e3, 2), "m")
position = np.sqrt(np.diag(fit.covariance)[:3]) * 1e3
print(f"the start's formal sigmas: {position[0]:.2f}, {position[1]:.2f}, {position[2]:.2f} m (x, y, z in ICRF)")
# [read]
assert fit.columns[:7] == [f"x0[{k}]" for k in range(6)] + ["Cd"] and len(fit.columns) == 6 + 1 + 3 * 8

# [check]
# Against the truth: the orbit flown in the truth universe, every 5 minutes.
flight = lo.trajectory.propagate(truth, orbit, START, END, mass=MASS, rtol=1e-13, atol=1e-13)
times = lo.time.grid(START, END, step=300.0)
apart = fit.state(times)[:, :3] - flight.state(times, center="Earth")[:, :3]
print(f"position error against the truth: {np.sqrt((apart**2).sum(axis=1).mean()) * 1e3:.2f} m RMS")
# [check]
assert np.sqrt((apart**2).sum(axis=1).mean()) < 2e-3

# [predict]
# The orbit predicted 6 hours past the arc: Cd from the fit, each empirical acceleration at its mean over the arc's
# last 6 hours. A consider sigma of 0.3 on Cd stands for what the density may do meanwhile.
until = END + 6 * lo.HOUR
formal = fit.predict(until)
prediction = fit.predict(until, consider={"Cd": 0.3})
later = lo.trajectory.propagate(truth, orbit, START, until, mass=MASS, rtol=1e-13, atol=1e-13)
miss = np.linalg.norm(prediction.state(until)[:3] - later.state(until, center="Earth")[:3]) * 1e3
sigma_formal = math.sqrt(np.trace(formal.covariance(until)[:3, :3])) * 1e3
sigma = math.sqrt(np.trace(prediction.covariance(until)[:3, :3])) * 1e3
print(f"after 6 hours: {miss:.0f} m from the truth; the position's sigma {sigma_formal:.0f} m formal, "
      f"{sigma:.0f} m with the consider sigma")

# As a CCSDS OEM: a state a minute (UTC) in GCRF, the covariance in RTN every 5 minutes.
oem = prediction.oem(END, until, object_name="EXAMPLE", originator="LUNORBIT", creation_date="2026-03-01T12:00:00")
text = oem.write()  # or oem.save(path)
segment = oem.segments[0]
along = math.sqrt(segment.covariances[-1][1, 1]) * 1e3
print(f"OEM: {len(segment.epochs)} states from {segment.metadata.start_time[:19]}, "
      f"{len(segment.covariances)} covariances; at {segment.covariance_epochs[-1][:19]} along-track {along:.0f} m")
# [predict]
assert miss < 60.0 and sigma_formal < sigma < 300.0
assert text.startswith("CCSDS_OEM_VERS") and len(segment.epochs) == 361 and len(segment.covariances) == 73

# [run]
# A determination from a run file (spec 0018), as the command line `lunorbit-od examples/leo_od.yaml` runs it: the
# file names a model file and a fixes file; the products' directory is overridden here.
run = od.run(examples / "leo_od.yaml", directory=tempfile.mkdtemp())
document = run.document
print(f"run {document['name']}: {document['statistics']['iterations']} iterations, {document['fixes']['used']} of "
      f"{document['fixes']['count']} fixes used, rms {document['statistics']['rms']:.3f}, "
      f"Cd = {document['estimate']['parameters'][0]['values'][0]:.3f}")
print("products:", sorted(document["products"]), "| inputs:", len(document["inputs"]), "files with their SHA-256")
# [run]
assert run.od.converged and run.prediction is not None
