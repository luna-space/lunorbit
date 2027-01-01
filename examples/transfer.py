# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/transfers.md (the interface's acceptance script A12, ADR-0036): a low-thrust
transfer designed and its law flown. A low orbit raised and its plane turned by an 80 mN thruster: the fastest
transfer of the averaged dynamics, the design read, then its law on an arc flown in the universe's dynamics and the
flight's end against the target. Run by ctest in the builds with the transfer design:

    PYTHONPATH=build/release/python python examples/transfer.py
"""

import math
import pathlib

import lunorbit as lo
from lunorbit import orbits
from lunorbit import transfer as tr
from lunorbit.trajectory import ArcThrust, propagate
from lunorbit.universe import Axes

folder = pathlib.Path(__file__).resolve().parent / "scenario" / "orbit"
J2, RADIUS = 1.0826e-3, 6378.1363  # the Earth's field: its J2 unnormalised, its radius [km]
G0 = 9.80665e-3  # km/s^2

# [design]
# 150 kg on a 500 km circle at 51.6 deg, to a circle 150 km higher at 51.9 deg, with the universe's 80 mN thruster.
# The averaged model has the body's gm and J2, the thrust [kN] and the exhaust velocity [km/s]; the state is the mean
# orbit and the mass; the target says what the arrival's mean elements are (the node and the perigee left free).
uni = lo.Universe.load(folder / "universe.yaml")
gm = uni.bodies["Earth"].gm
hall = uni.spacecraft["sat"].thrusters["hall"]
MASS, A0, I0, A1, I1 = 150.0, 6878.0, math.radians(51.6), 7028.0, math.radians(51.9)

model = tr.AveragedModel(mu=gm, thrust=hall.thrust.value, exhaust=G0 * hall.specific_impulse.value, j2=J2,
                         radius=RADIUS)  # fmt: skip
start = tr.averaged_state(A0, 0.0, I0, 0.0, 0.0, MASS)  # a, e, i, raan, aop, mass
setup = tr.TransferSetup(model, start, tr.TransferTarget(a=A1, i=I1, e=0.0), nodes=6)
design = tr.collocated_transfer(setup, 40)
print(f"{design.stop} after {design.iterations} iterations: {design.duration / 86400.0:.3f} days, "
      f"{design.delta_v * 1e3:.2f} m/s, {design.propellant:.3f} kg")  # fmt: skip
# [design]
assert design.converged and design.met and 2.0 < design.duration / 86400.0 < 2.3

# [read]
# The design along its mesh: the mean orbit at each time, and where on a revolution it thrusts (here everywhere:
# the model's thrust fraction is one). Edelbaum's formula for the same change with a constant yaw is the classic check.
for k in range(0, len(design.times), 20):
    el = tr.averaged_elements(design.states[k])
    print(f"day {design.times[k] / 86400.0:5.3f}: a {el['a']:8.3f} km, i {math.degrees(el['i']):7.4f} deg, "
          f"{el['mass']:7.3f} kg")  # fmt: skip
classic, yaw = tr.edelbaum(gm, A0, A1, I1 - I0)
print(f"Edelbaum's transfer: {classic * 1e3:.2f} m/s at a yaw of {math.degrees(yaw):.1f} deg")
# [read]
assert design.delta_v < classic and abs(tr.averaged_elements(design.end)["a"] - A1) < 1e-6

# [fly]
# The law on an arc of a trajectory, flown in the universe's dynamics `leo`: the field to degree 8, the Moon, the
# Sun and the drag, of which the design has J2 alone. The design's frame is the Earth's equator at the start: axes of
# a copy of the universe, fixed at the epoch. Its start is a mean orbit, so the flight starts from that orbit's
# osculating state.
T0 = lo.Epoch("2026-03-01T00:00:00 TDB")
flown = uni.copy()
flown.axes.append(Axes(name="start", type="equator", body="Earth", epoch=T0))
law = tr.design_law(setup, design, "start", free=False)
state = orbits.osculating_state([A0, 0.0, 0.0, I0, 0.0, 0.0], gm, j2=J2, radius=RADIUS)  # a, ex, ey, i, raan, u
flight = propagate(flown, orbits.CartesianOrbit.of(state, center="Earth", frame="start"), T0, law.duration,
                   mass=MASS, dynamics="leo", spacecraft="sat", thrust=ArcThrust(thruster="hall", law=law.law))  # fmt: skip
end = flight.arcs[0].end
at_end = flight.state(end.epoch, center="Earth", axes="equator")  # the equator of date, as J2 is about it
mean = orbits.mean_elements(at_end, gm, j2=J2, radius=RADIUS)
print(f"flown for {(end.epoch - T0) / 86400.0:.3f} days: a mean a of {mean[0]:.3f} km, "
      f"i {math.degrees(mean[3]):.4f} deg, e {math.hypot(mean[1], mean[2]):.5f}, {end.mass:.3f} kg")  # fmt: skip
# [fly]
assert abs(mean[0] - A1) < 0.5 and abs(math.degrees(mean[3] - I1)) < 0.005
assert abs(end.mass - (MASS - design.propellant)) < 1e-6
