# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The program behind docs/guide/python.md: a model from a file, changed and built in Python, propagated with
derivatives. Run by ctest when the Python bindings are built:

    PYTHONPATH=build/gcc/python python examples/model.py oracle/cache examples/earth_orbit.yaml
"""

import sys

import numpy as np

import lunorbit

np.set_printoptions(precision=6, suppress=True)
kernels, model_file = sys.argv[1], sys.argv[2]

# [read]
# A model description from a file: the same types and fields as in C++ and in YAML.
d = lunorbit.model.ModelDescription.read(open(model_file).read(), file=model_file)
print(d.bodies[0])
# [read]

# [change]
# Change it in Python, here with a parameter that scales the Moon's pull, and build it.
d.parameters = [lunorbit.universe.Parameter(name="moon_scale")]
d.dynamics.forces[2] = lunorbit.universe.ThirdBody(body="Moon", scale="moon_scale", indirect_oblateness=True)
model = d.build(directory=kernels)
# [change]

# [propagate]
t0 = lunorbit.Epoch("2026-01-01T00:00:00 TDB")
t1 = t0 + 86400.0
x0 = np.array([6778.137, 0.0, 0.0, 0.0, 4.766, 6.009])  # km, km/s
traj = lunorbit.model.propagate(model, t0, x0, t1)
print("x(t1) =", traj.x)
print("x(t0 + 1 h) =", traj.state(t0 + 3600.0))
# [propagate]

# [derivatives]
# The STM and the derivatives with respect to every model parameter, at any epoch of the arc.
at = lunorbit.model.propagate_derivatives(model, t0, x0, t1).at(t1)
print("STM row 0:", at.phi[0])
print("d r(t1) / d moon_scale:", at.psi[:3, 0], "km")
# [derivatives]

# [stormer-cowell]
# Stormer-Cowell for orbits: one evaluation per step at a fixed step, chosen by the step rule unless step= is given.
sc = lunorbit.model.propagate(model, t0, x0, t1, method="stormer_cowell")
print(f"difference to DOP853: {np.abs(sc.x[:3] - traj.x[:3]).max() * 1e3:.1e} m")
print("evaluations:", sc.evaluations, "against", traj.evaluations)
# [stormer-cowell]

# [dict]
# Descriptions convert to and from dictionaries in the file's form (values with units as text).
print(d.bodies[1].to_dict())
print(lunorbit.model.Body.from_dict({"name": "Mars", "naif_id": 4, "gm": "42828.37 km^3/s^2"}))
# [dict]
