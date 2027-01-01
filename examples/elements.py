# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/orbits.md, sections 1 to 4 (the interface's acceptance script A3, ADR-0036): a state
as Keplerian, equinoctial and circular elements and back; anomalies, the period, the apsides and J2's secular rates;
a document's orbit as the state it is at an epoch, and a flight's states as rows of elements; J2's mean elements
along the flight. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gate/python python examples/elements.py
"""

import math
import pathlib

import numpy as np

import lunorbit as lo
from lunorbit import orbits

uni = lo.Universe.load(pathlib.Path(__file__).resolve().parent / "scenario" / "universe.yaml")
earth = uni.bodies["Earth"]

# [elements]
# Six numbers about a body of gm mu [km^3/s^2]: the state's elements in a form named, and the elements' state.
mu = earth.gm
x = [3637.420, 1974.975, 5733.371, -4.317796, -4.424624, 4.266369]   # km and km/s
a, e, i, raan, aop, ta = orbits.elements(x, mu)                      # Keplerian by default, the angles in rad
print(f"a {a:.2f} km, e {e:.5f}, i {math.degrees(i):.3f} deg, node {math.degrees(raan):.3f} deg")
for form, columns in orbits.FORMS.items():
    print(form, columns, orbits.elements(x, mu, form))
back = orbits.state([a, e, i, raan, aop, ta], mu)                    # and the state again
# [elements]
assert np.allclose(back, x, rtol=1e-13, atol=1e-11) and list(orbits.FORMS) == ["keplerian", "equinoctial", "circular"]
assert abs(a - 7078.0) < 0.01 and abs(e - 0.001) < 1e-5 and abs(math.degrees(i) - 98.19) < 1e-4

# [closed]
# Anomalies, and the closed forms: the period, the apsides, what J2 does to the orbit on average.
mean = orbits.anomaly(ta, e, of="true", to="mean")
later = orbits.anomaly(mean + orbits.mean_motion(a, mu) * 600.0, e)  # the true anomaly ten minutes on, two bodies
period = orbits.period(a, mu)
periapsis, apoapsis = orbits.apsides(a, e)
node, perigee, anomaly = orbits.secular_rates(a, e, i, mu=mu, j2=earth.j2, radius=earth.radius)
print(f"period {period / 60.0:.2f} min, {periapsis - earth.radius:.0f} x {apoapsis - earth.radius:.0f} km")
per_day = math.degrees(lo.DAY)
print(f"the node moves by {node * per_day:+.4f} deg a day, the perigee by {perigee * per_day:+.3f}")
# [closed]
assert 98.0 < period / 60.0 < 99.5 and 690.0 < periapsis - earth.radius < apoapsis - earth.radius < 710.0
assert abs(math.degrees(node) * lo.DAY - 0.9856) < 0.002  # sun-synchronous: 360 degrees a year
assert abs(orbits.anomaly(later, e, of="true", to="mean") - mean - orbits.mean_motion(a, mu) * 600.0) < 1e-12

# [orbit]
# A document's orbit is about a body along a universe's axes: the state it is at an epoch, about any body and along
# any axes, is what a flight from it starts at.
t0 = lo.Epoch("2026-01-02T00:00:00 UTC")
orbit = orbits.KeplerianOrbit.of([a, e, i, raan, aop, ta], center="Earth", frame="icrf")
print(orbit.state(uni, t0))                                          # about the Earth in ICRF: x again
print(orbit.state(uni, t0, axes="itrf"))                             # along the Earth-fixed axes
of_date = orbits.KeplerianOrbit.of([a, e, i, raan, aop, ta], center="Earth", frame="date")
print(of_date.state(uni, t0))                                        # the same elements in the equator of date
flight = lo.propagate(uni, orbit, t0, lo.DAY)                        # a day in the universe's J2 dynamics
# [orbit]
assert np.array_equal(flight.start.x, orbit.state(uni, t0)) and np.allclose(flight.start.x, x, rtol=1e-13, atol=1e-11)
# The equator of date is 0.15 degrees from ICRF's in 2026: 15 km at this radius.
apart = np.linalg.norm(of_date.state(uni, t0)[:3] - np.asarray(x[:3]))
assert 5.0 < apart < 30.0 and np.allclose(of_date.state(uni, t0, axes="date")[:3], x[:3], rtol=1e-12, atol=1e-9)

# [rows]
# Rows in, rows out: the flight's states every minute as elements.
grid = lo.time.grid(t0, t0 + lo.DAY, step=60.0)
states = flight.state(grid, center="Earth")                          # n x 6, in ICRF
osculating = orbits.elements(states, mu, "circular")                 # a, ex, ey, i, raan, u: a row an epoch
print(f"the osculating a swings by {np.ptp(osculating[:, 0]):.2f} km over the day")
# [rows]
assert states.shape == osculating.shape == (1441, 6) and 10.0 < np.ptp(osculating[:, 0]) < 25.0
assert np.array_equal(osculating[7], orbits.elements(states[7], mu, "circular"))

# [mean]
# J2's short-period terms removed (Eckstein and Ustinov's mean elements, for near-circular orbits): the mean
# semi-major axis holds where the osculating one swings, and the mean node drifts at the secular rate. The states'
# x-y plane must be the equator J2 is about: ICRF's in this universe's dynamics.
means = orbits.mean_elements(states, mu, j2=earth.j2, radius=earth.radius)    # a, ex, ey, i, raan, aop + M
drift = math.degrees(means[-1, 4] - means[0, 4])
print(f"the mean a holds within {np.ptp(means[:, 0]) * 1e3:.1f} m; the mean node moved by {drift:+.4f} deg in the day")
again = orbits.osculating_state(means[0], mu, j2=earth.j2, radius=earth.radius)
# [mean]
assert np.ptp(means[:, 0]) < 0.005 and abs(drift - math.degrees(node) * lo.DAY) < 0.005
assert np.allclose(again, states[0], rtol=0, atol=1e-8)
