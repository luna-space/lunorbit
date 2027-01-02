# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""An orbit determined from laser ranges (docs/guide/tracking.md, section 7): stations placed by their coordinates, a
laser ranging file read, the estimate with the air of light and the stations' solid tide, and what each of them is
worth."""

import pathlib

import numpy as np

import lunorbit as lo
from lunorbit import od

examples = pathlib.Path(__file__).resolve().parent

# [stations]
# Laser stations by their coordinates [km] in the Earth-fixed axes, as a station solution gives them (ITRF, at the
# epoch of the arc). The names are the numbers the files call them by.
uni = lo.Universe.load(examples / "scenario" / "orbit" / "universe.yaml")
places = {
    "9001": [3513.6, 778.9, 5248.2],
    "9002": [-2389.0, 5043.3, -3078.5],
    "9003": [1130.7, -4831.4, 3994.1],
}
for name, position in places.items():
    uni.stations.append(uni.station_at(name, position))
# [stations]

# [file]
# Half a day's normal points of a sphere covered in reflectors, 25 cm of which are between the surface they answer
# from and the centre of mass. The sigma is the data's and the models' together: 1 cm.
points = od.Tracking.load_crd(examples / "laser_points.crd", sigma=1e-5, centre_of_mass=2.51e-4)
print(points)
print(points.light[0])
# [file]

# [estimate]
START = lo.Epoch("2026-03-02T00:00:00 UTC")
END = START + 12 * lo.HOUR
first = np.array([-2200.0, 3592.0, 11494.0, 5.307, 2.084, 0.386])  # ICRF, a few kilometres off
fit = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, troposphere=True, station_tides=True)
print(f"converged: {fit.converged} in {fit.iterations} iterations, rms {fit.rms:.2f}, {fit.edited} edited")
for name, s in fit.tracking.statistics.items():
    print(f"  {name}: {s.measurements} points, rms {s.rms * 1e6:.1f} mm")
print(f"position at the start: +- {np.linalg.norm(fit.sigma[:3]) * 1e6:.0f} mm")
# [estimate]

# [without]
# The same without the tide, and without the air.
rigid = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, troposphere=True)
vacuum = od.estimate(uni, START, END, points, x0=first, mass=400.0, max_step=120.0, station_tides=True)
for name, estimate in (("without the tide", rigid), ("without the air", vacuum)):
    left = estimate.tracking.residuals[estimate.tracking.used]
    print(f"{name}: residuals {np.sqrt((left**2).mean()) * 1e3:.3f} m, {estimate.edited} edited, "
          f"the start moved by {np.linalg.norm(estimate.x0[:3] - fit.x0[:3]) * 1e3:.2f} m")
# [without]
