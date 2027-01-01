# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Low-thrust transfers: the averaged design, its law flown, the attitude along it (spec 0042 section 4.5, part 2).

A transfer between two orbits about one body at low thrust, over many revolutions, is designed in the averaged
dynamics: the state is the mean orbit ( p, f, g, h, k ) and the mass, and each revolution's thrust direction follows
from five costates given at a few nodes in time. The design finds the costates and the duration:

    import math
    import lunorbit as lo
    from lunorbit import transfer

    model = transfer.AveragedModel( mu=398600.4418, thrust=8e-5, exhaust=15.69, j2=1.0826e-3, radius=6378.1363 )
    start = transfer.averaged_state( 6878.0, 0.0, math.radians( 51.6 ), 0.0, 0.0, 150.0 )   # a, e, i, raan, aop, mass
    target = transfer.TransferTarget( a=7028.0, i=math.radians( 51.9 ), e=0.0 )
    setup = transfer.TransferSetup( model, start, target, nodes=6 )
    design = transfer.collocated_transfer( setup, 40 )
    design.converged, design.duration, design.delta_v, design.propellant

    law = transfer.design_law( setup, design, "icrf" )      # for an arc of a trajectory: law.law, law.duration
    thrust = lo.trajectory.ArcThrust( thruster="hall", law=law.law )

Units are the engine's: km, km/s, s, kg, rad, and kN for a thrust. What a call is about comes by position, every
option by keyword.

The model and the setup: `AveragedModel` (the body's gm, the thrust and the exhaust velocity; J2, J3, drag, the Sun
and the Moon averaged; a thrust fraction a revolution, eclipses, a zone about the Sun's line), `AveragedBodies`,
`AveragedDrag`, `TransferTarget` (either end's mean elements, given, free or in a range), `PathConstraint`,
`TransferSetup`, and for several phases `PhaseSetup`, `PhasedSetup`.

The designs: `collocated_transfer` (the fastest, or the least propellant for a given duration), `collocated_phases`,
`overshoot` and `node_miss` (the node closed by a detour in altitude), and in a built model's full dynamics
`hybrid_transfer`, `joint_transfer`, `full_shooting`.

A design read and flown: `law_end`, `law_states`, `thrust_profile`, `averaged_rates`; `design_law` (the law for a
trajectory's arc, flown with the trajectory); `fly_transfer` and `fly_samples` (in a built model); `coasting_mean` and
`coasting_state` (a flown state's mean orbit and back). The transfer's frame: `equator_axes` about the Earth (a built
model's), `moon_equator_axes` about the Moon (a universe's).

The attitude along a design: `attitude_over_revolution`, `attitudes_along`, `attitude_transfer`, `AttitudeLimits`.

The module is there in the builds with the transfer design (every wheel); a development build without it has no
`lunorbit.transfer`.
"""

from __future__ import annotations

import numpy as np

try:
    from ._lunorbit import _transfer as _native
except ImportError as error:  # a build without LUNORBIT_TRANSFER_DESIGN (the quick presets; no wheel is one)
    raise ImportError(
        "lunorbit.transfer: this build of lunorbit leaves the transfer design out (LUNORBIT_TRANSFER_DESIGN is off)"
    ) from error

from ._lunorbit._transfer import (
    AttitudeLimits,
    AttitudeRevolution,
    AttitudeTransfer,
    AveragedBodies,
    AveragedDrag,
    AveragedModel,
    CoastingState,
    CollocatedTransfer,
    DesignLaw,
    FlownSamples,
    FlownTransfer,
    FullShootingTransfer,
    HybridStep,
    HybridTransfer,
    JointTransfer,
    Overshoot,
    PathConstraint,
    PhasedSetup,
    PhasedTransfer,
    PhaseSetup,
    TransferSensitivity,
    TransferSetup,
    TransferTarget,
    attitude_over_revolution,
    attitude_transfer,
    attitudes_along,
    averaged_elements,
    averaged_rates,
    averaged_start,
    averaged_state,
    coasting_mean,
    coasting_state,
    collocated_phases,
    collocated_transfer,
    design_law,
    edelbaum,
    equator_axes,
    fly_samples,
    fly_transfer,
    full_shooting,
    hybrid_transfer,
    j2_rates,
    joint_transfer,
    law_end,
    law_states,
    low_precision_bodies,
    mesh_cone,
    node_miss,
    overshoot,
    thrust_profile,
)

from ._lunorbit import Epoch
from ._lunorbit.universe import Axes, Universe

del _native


def moon_equator_axes(
    universe: Universe, epoch: Epoch, *, model: str = "pa", dynamics: str | None = None
) -> np.ndarray:
    """The axes of a low-thrust transfer about the Moon (spec 0041 (7)): z the Moon's pole in its `model` axes (`pa`:
    DE440's principal axes, the Moon's field's; `me`; `iau`) at `epoch`, fixed; x ICRF's x turned onto that equator, as
    the Earth's equator axes take it. The rotation from ICRF to them, by rows: the `axes` of `fly_transfer`,
    `full_shooting` and `coasting_mean` about the Moon, and the `frame` of `AveragedBodies( center='moon' )`.

    The universe is the flight's: the Moon's body (named `Moon` or NAIF 301) and the files its `model` needs; `dynamics`
    the one whose ephemerides serve (its first by default)."""
    moon = next((b.name for b in universe.bodies if b.name == "Moon" or b.naif_id == 301), None)
    if moon is None:
        raise ValueError(f"moon_equator_axes: universe '{universe.name}' has no Moon (a body named Moon or NAIF 301)")
    names = {a.name for a in universe.axes}
    name = next(f"_moon_{model}_{k}" for k in range(len(names) + 1) if f"_moon_{model}_{k}" not in names)
    with_axes = universe.copy()  # it shares what the universe keeps of its files
    with_axes.axes = [*universe.axes, Axes(name=name, type="body_fixed", body=moon, model=model)]
    pole = np.asarray(with_axes.transform("icrf", name, epoch, dynamics=dynamics))[2, :3]
    z = pole / np.linalg.norm(pole)
    x = np.array([1.0, 0.0, 0.0]) - z[0] * z
    x /= np.linalg.norm(x)
    return np.vstack([x, np.cross(z, x), z])


__all__ = [
    "AttitudeLimits",
    "AttitudeRevolution",
    "AttitudeTransfer",
    "AveragedBodies",
    "AveragedDrag",
    "AveragedModel",
    "CoastingState",
    "CollocatedTransfer",
    "DesignLaw",
    "FlownSamples",
    "FlownTransfer",
    "FullShootingTransfer",
    "HybridStep",
    "HybridTransfer",
    "JointTransfer",
    "Overshoot",
    "PathConstraint",
    "PhaseSetup",
    "PhasedSetup",
    "PhasedTransfer",
    "TransferSensitivity",
    "TransferSetup",
    "TransferTarget",
    "attitude_over_revolution",
    "attitude_transfer",
    "attitudes_along",
    "averaged_elements",
    "averaged_rates",
    "averaged_start",
    "averaged_state",
    "coasting_mean",
    "coasting_state",
    "collocated_phases",
    "collocated_transfer",
    "design_law",
    "edelbaum",
    "equator_axes",
    "fly_samples",
    "fly_transfer",
    "full_shooting",
    "hybrid_transfer",
    "j2_rates",
    "joint_transfer",
    "law_end",
    "law_states",
    "low_precision_bodies",
    "mesh_cone",
    "moon_equator_axes",
    "node_miss",
    "overshoot",
    "thrust_profile",
]
