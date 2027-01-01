# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""From impulses to finite burns (spec 0036 section 10; a part of lunorbit.problem, spec 0042 section 4.5): a trajectory
whose burns are impulses becomes one whose burns are arcs of their thrusters, as a draft of scenario documents to review
or to solve.

Pure Python on the trajectory's flight: each burn is flown once or twice on its own, to the energy its impulse gave and in its
direction, which is what lets the whole trajectory be solved from the impulses' answer at once."""

from __future__ import annotations

import dataclasses
import math
import re
from collections.abc import Sequence

import numpy as np

from ._drafts import ScenarioDraft, readable
from ._lunorbit import Epoch, Error
from ._lunorbit import trajectory as tj
from ._lunorbit._orbits import CartesianOrbit, KeplerianOrbit
from ._lunorbit._problem import Problem, Scenario
from ._lunorbit.universe import Bicircular, CircularThreeBody, Universe
from ._lunorbit.trajectory import (
    Adjustable, AdjustableEpoch, Arc, ArcThrust, Control, EndCondition, fixed, SphericalLaw, StereographicLaw,
    TimelineEntry, Trajectory,
)

_STANDARD_GRAVITY = 9.80665e-3  # [km/s^2]
_COMPONENTS = ("x", "y", "z", "vx", "vy", "vz")


@dataclasses.dataclass(frozen=True)
class Burn:
    """One impulse made a burn: its size as the impulse had it, and the arc's duration and masses, the gravity losses
    in them."""

    name: str
    thruster: str
    delta_v: float  # [km/s]
    duration: float  # [s]
    mass_before: float  # [kg]
    mass_after: float  # [kg]
    turned_over: bool = False  # it turns the orbital momentum over, so its law is written in ICRF's axes


@dataclasses.dataclass(frozen=True)
class FiniteBurnDraft(ScenarioDraft):
    """A trajectory with its impulses made finite burns: a draft to review or to solve, and the burns."""

    burns: tuple[Burn, ...]


def _at(value: Adjustable, new: float) -> Adjustable:
    """`value` moved to `new`, its bounds and scale kept."""
    return Adjustable(new, free=value.free, min=value.min, max=value.max, scale=value.scale)


def _later(epoch: Epoch, dt: float) -> Epoch:
    """The epoch `dt` [s] later, to the nanosecond, so that its text has no more digits than its seconds."""
    return Epoch(re.sub(r"(\.\d{9})\d*", r"\1", str(epoch + dt + 5e-10)))


def _at_epoch(epoch: AdjustableEpoch, dt: float) -> AdjustableEpoch:
    """`epoch` moved by `dt` [s], its bounds and scale kept."""
    moved = _later(epoch.value, dt)
    return AdjustableEpoch(moved, free=epoch.free, min=epoch.min, max=epoch.max, scale=epoch.scale)


def _moved(control: TimelineEntry, dt: float, gm: dict[str, float]) -> TimelineEntry:
    """A control point `dt` [s] along its own two-body ellipse, its freedoms kept."""
    orbit, epoch = control.orbit, control.epoch
    if not isinstance(orbit, KeplerianOrbit) or not 0.0 <= orbit.eccentricity.value < 1.0:
        raise ValueError(
            f"finite_burns: the burn at {control.name} starts from the control point itself: that needs a Keplerian "
            f"ellipse to move it along, a Cartesian state with its six components free, or a coast between the two"
        )
    e = orbit.eccentricity.value
    if orbit.semi_major_axis is not None:
        a = orbit.semi_major_axis.value
    else:
        a = orbit.periapsis_radius.value / (1.0 - e)
    half = 0.5 * orbit.true_anomaly.value
    turns = round(half / math.pi)  # whole revolutions, kept
    eccentric = 2.0 * math.atan(math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(half - turns * math.pi))
    mean = eccentric - e * math.sin(eccentric) + math.sqrt(gm[orbit.center] / a**3) * dt
    turns += round(mean / math.tau)
    mean = math.remainder(mean, math.tau)
    eccentric = mean
    for _ in range(50):  # Kepler's equation by Newton's method
        step = (eccentric - e * math.sin(eccentric) - mean) / (1.0 - e * math.cos(eccentric))
        eccentric -= step
        if abs(step) < 1e-14:
            break
    anomaly = 2.0 * (math.atan(math.sqrt((1.0 + e) / (1.0 - e)) * math.tan(0.5 * eccentric)) + turns * math.pi)
    moved = control.copy()
    orbit = orbit.copy()
    orbit.true_anomaly = _at(orbit.true_anomaly, anomaly)
    moved.orbit = orbit
    moved.epoch = _at_epoch(epoch, dt)
    return moved


def _shortened(coast: TimelineEntry, by: float, burn: str) -> TimelineEntry:
    """A coast given `by` [s] less, where it ends after a duration; one that ends at an event or an epoch stays."""
    duration = coast.end.duration
    if duration is None:
        return coast
    if duration.value <= by:
        raise ValueError(
            f"finite_burns: {coast.name} lasts {duration.value:.0f} s, less than the {by:.0f} s {burn} takes of it"
        )
    out = coast.copy()
    out.end = EndCondition(duration=_at(duration, duration.value - by))
    return out


@dataclasses.dataclass(frozen=True)
class _Sized:
    """A burn's length, what of it lies on the impulse's known side, and its masses."""

    duration: float
    known_side: float
    mass_before: float
    mass_after: float


class _Sizer:
    """The length and the place of a trajectory's burns (spec 0036 section 10.2), each flown on its own."""

    def __init__(self, universe: Universe, trajectory: Trajectory):
        self.universe = universe
        self.spacecraft = trajectory.spacecraft
        self.entries = list(trajectory.timeline)  # as the impulses had them
        self.gm = {b.name: b.gm for b in universe.bodies}
        self.centers = {d.name: d.center for d in universe.dynamics}
        names = [e.name for e in self.entries if e.type in ("flight", "impulse")]
        self.flown = dict(zip(names, trajectory.fly(universe, dense=False).arcs))

    def dynamics(self, k: int) -> str:
        """The dynamics that give the impulse at k its centre and axes: the nearest flight's after it, else before."""
        after = [e.dynamics for e in self.entries[k + 1 :] if e.type == "flight"]
        before = [e.dynamics for e in self.entries[:k] if e.type == "flight"]
        if not after and not before:
            raise ValueError(f"finite_burns: no coast beside {self.entries[k].name} gives its burn a dynamics")
        return after[0] if after else before[-1]

    def _fly(self, start: TimelineEntry, arc: TimelineEntry, backward: bool, **settings):
        timeline = [arc, start] if backward else [start, arc]
        flown = Trajectory(name=arc.name, spacecraft=self.spacecraft, timeline=timeline)
        return flown.fly(self.universe, dense=False, **settings).arcs[0]

    def _state(self, name: str, state, mass: float, dynamics: str) -> TimelineEntry:
        x = dict(zip(_COMPONENTS, (float(v) for v in state.x)))
        orbit = CartesianOrbit(center=self.centers[dynamics], frame="icrf", **x)
        return Control(name, state.epoch, mass, orbit)

    def turns_over(self, k: int) -> bool:
        """Whether the impulse at k turns the orbital momentum by more than 90 deg: RTN and TNW would turn over with it
        in the middle of the burn, where no arc in them can be flown (spec 0032 section 12.8)."""
        law = self.entries[k].law
        if not isinstance(law, (SphericalLaw, StereographicLaw)) or law.frame == "icrf":
            return False
        arc = self.flown[self.entries[k].name]
        before, after = (np.cross(s.x[:3], s.x[3:]) for s in (arc.start, arc.end))
        return float(before @ after) < 0.0

    def law(self, k: int):
        """The burn's law: the impulse's own, or where it turns the momentum over the direction it had, in ICRF's
        axes."""
        law = self.entries[k].law
        if not self.turns_over(k):
            return law
        arc = self.flown[self.entries[k].name]
        d = np.asarray(arc.end.x)[3:] - np.asarray(arc.start.x)[3:]
        d /= np.linalg.norm(d)
        given = (law.in_plane, law.out_of_plane) if isinstance(law, SphericalLaw) else (law.u, law.w)
        scale = given[0].scale if isinstance(law, SphericalLaw) else None
        angles = math.atan2(d[1], d[0]), math.asin(max(-1.0, min(1.0, float(d[2]))))
        free = any(a.free for a in given)
        angles = [tj.free(a, scale=scale or 1e-2) if free else fixed(a) for a in angles]
        return SphericalLaw(frame="icrf", in_plane=angles[0], out_of_plane=angles[1])

    def moved(self, k: int, dt: float, backward: bool) -> TimelineEntry:
        """The control point beside the impulse at k, `dt` [s] along its coast: a Keplerian one on its own ellipse, a
        Cartesian one whose components are all free by a flight in the burn's dynamics."""
        control = self.entries[k + 1 if backward else k - 1]
        orbit, epoch = control.orbit, control.epoch
        if not isinstance(orbit, CartesianOrbit) or not all(getattr(orbit, n).free for n in _COMPONENTS):
            return _moved(control, dt, self.gm)
        if dt == 0.0:
            return control
        dynamics = self.dynamics(k)
        arc = self.flown[self.entries[k].name]
        known = arc.end if backward else arc.start
        coast = Arc("coast", dynamics, EndCondition(duration=abs(dt)))
        flown = self._fly(self._state("impulse", known, known.mass, dynamics), coast, dt < 0.0)
        reached = flown.start if dt < 0.0 else flown.end
        x = self._about(orbit.center, reached, dynamics)
        if orbit.frame != "icrf":
            x = np.asarray(self.universe.transform("icrf", orbit.frame, reached.epoch, dynamics=dynamics)) @ x
        values = {n: _at(getattr(orbit, n), float(v)) for n, v in zip(_COMPONENTS, x)}
        out = control.copy()
        out.orbit = CartesianOrbit(center=orbit.center, frame=orbit.frame, **values)
        out.epoch = _at_epoch(epoch, dt)
        return out

    def _joined(self, k: int, earlier: float, mass: float, backward: bool) -> TimelineEntry:
        """The state the burn at k starts from, `earlier` [s] before the impulse (after it, flown backward)."""
        impulse = self.entries[k]
        beside = self.entries[k + 1 if backward else k - 1]
        dt = earlier if backward else -earlier
        if beside.type == "control":
            return self.moved(k, dt, backward)
        dynamics = self.dynamics(k)
        known = self.flown[impulse.name].end if backward else self.flown[impulse.name].start
        here = self._state("impulse", known, mass, dynamics)
        if earlier == 0.0:
            return here
        coast = Arc("coast", beside.dynamics, EndCondition(duration=earlier))
        flown = self._fly(here, coast, not backward)
        return self._state("joined", flown.end if backward else flown.start, mass, beside.dynamics)

    def _about(self, body: str, state, dynamics: str) -> np.ndarray:
        """A state of a flight in `dynamics` about a body."""
        if body == self.centers[dynamics]:
            return np.asarray(state.x)
        # Read from a flight of a second, as in a three-body problem the bodies move on its circles.
        coast = Arc("coast", dynamics, EndCondition(duration=1.0))
        start = self._state("here", state, state.mass, dynamics)
        once = Trajectory(name="here", spacecraft=self.spacecraft, timeline=[start, coast])
        flight = once.fly(self.universe)
        functions = {n: f"{body}.{n}(icrf)" for n in _COMPONENTS}
        values = flight.value(functions, [state.epoch])
        return np.array([values[n][0] for n in _COMPONENTS])

    def _body(self, state, dynamics: str) -> tuple[str, np.ndarray]:
        """The body whose orbit a burn is measured by, and the state about it: the dynamics' centre, or about a
        barycentre the one of the two bodies that pulls the most there."""
        center = self.centers[dynamics]
        force = next(d for d in self.universe.dynamics if d.name == dynamics).forces[0]
        if not isinstance(force, (CircularThreeBody, Bicircular)):
            return center, np.asarray(state.x)
        about = {b: self._about(b, state, dynamics) for b in (force.body, force.secondary)}
        body = max(about, key=lambda b: self.gm[b] / float(about[b][:3] @ about[b][:3]))
        return body, about[body]

    def _movable(self, k: int, backward: bool) -> bool:
        j = k + 1 if backward else k - 1
        if not 0 <= j < len(self.entries):
            return False
        beside = self.entries[j]
        return beside.type == "control" or (beside.type == "flight" and beside.end.duration is not None)

    def size(self, k: int, exhaust: float, thrust: float, shift: float) -> _Sized:
        """The burn of the impulse at k, `shift` [kg] the mass that the chain's burns before it took beyond their
        impulses (negative where flown forward)."""
        impulse = self.entries[k]
        arc = self.flown[impulse.name]
        backward = arc.direction == "backward"
        known, reached = (arc.end, arc.start) if backward else (arc.start, arc.end)
        mass = known.mass + shift
        delta_v, flow = impulse.delta_v.value, thrust / exhaust
        rocket = mass * abs(1.0 - math.exp((1.0 if backward else -1.0) * delta_v / exhaust)) / flow
        movable = self._movable(k, backward)

        def sized(duration: float, known_side: float) -> _Sized:
            burnt = flow * duration
            before, after = (mass + burnt, mass) if backward else (mass, mass - burnt)
            return _Sized(duration, known_side, before, after)

        dynamics = self.dynamics(k)
        body, known_x = self._body(known, dynamics)
        gm = self.gm.get(body)
        reached_x = known_x + np.asarray(reached.x) - np.asarray(known.x)  # an instant apart
        v0, v1 = known_x[3:], reached_x[3:]
        # The energy changes along the burn as the velocity's share in the burn's direction: where that is small in the
        # mean (a burn across the velocity) or at the end (one that takes most of it away) it does not tell the length.
        mean, end = 0.5 * (v0 + v1), float(v1 @ (v1 - v0))
        share = float(mean @ (v1 - v0))
        if (
            gm is None
            or delta_v < 1e-9
            or abs(share) < 0.5 * delta_v * np.linalg.norm(mean)
            or end * share < 0.5 * share**2
        ):
            return sized(rocket, 0.5 * rocket if movable else 0.0)

        energy, apsis, normal = _conic(reached_x, gm)
        burn = Arc(
            impulse.name,
            dynamics,
            EndCondition(event=f"{body}.c3 = {energy!r} km^2/s^2"),
            thrust=ArcThrust(thruster=impulse.thruster, law=self.law(k)),
        )
        longest = 0.9 * mass / flow

        def flown(known_side: float):
            start = self._joined(k, known_side, mass, backward)
            try:
                out = self._fly(start, burn, backward, event_search=longest)
            except Error as e:
                raise ValueError(
                    f"finite_burns: {impulse.name} with {thrust * 1e3:.6g} N does not reach the orbit of its impulse "
                    f"with nine tenths of the mass spent: the thrust is too low for one burn ({e})"
                ) from e
            return (out.start if backward else out.end), out.end.epoch - out.start.epoch

        side = 0.5 * rocket if movable else 0.0
        end, duration = flown(side)
        if not movable:
            return sized(duration, 0.0)
        if np.linalg.norm(apsis) < 0.01:  # nearly a circle: no direction to keep
            return sized(duration, 0.5 * duration)
        # The apsis turned into the impulse's direction, by the secant method from the rate of the known orbit.
        r0 = known_x[:3]
        slope = float(np.linalg.norm(np.cross(r0, v0)) / (r0 @ r0)) * (1.0 if backward else -1.0)
        last = None
        for _ in range(8):
            _, e, _ = _conic(self._about(body, end, dynamics), gm)
            off = math.atan2(float(np.cross(apsis, e) @ normal), float(apsis @ e))
            if abs(off) < 1e-6:
                return sized(duration, side)
            if last is not None and side != last[0] and off != last[1]:
                slope = (off - last[1]) / (side - last[0])
            last = (side, off)
            side = min(max(side - off / slope, 0.0), duration)
            end, duration = flown(side)
        return sized(duration, 0.5 * duration)


def _conic(x, gm: float) -> tuple[float, np.ndarray, np.ndarray]:
    """A state's C3 [km^2/s^2], eccentricity vector and orbit normal."""
    r, v = np.asarray(x)[:3], np.asarray(x)[3:]
    h = np.cross(r, v)
    distance = float(np.linalg.norm(r))
    return float(v @ v) - 2.0 * gm / distance, np.cross(v, h) / gm - r / distance, h / np.linalg.norm(h)


def _refuse_delta_v(problem: Problem) -> None:
    """A problem that counts impulses has no meaning for burns."""
    if problem.objective is not None and problem.objective.function == "delta_v":
        raise ValueError(
            "finite_burns: the objective delta_v counts impulses alone, and a burn is none: use the final mass, "
            "'maximise mass @ POINT'"
        )
    for c in problem.constraints:
        if c.function == "delta_v":
            raise ValueError(
                f"finite_burns: the constraint {c.name} is on an impulse's delta_v, and a burn has none: constrain the "
                f"mass after it"
            )


def finite_burns(scenario: Scenario, *, keep: Sequence[str] = ()) -> FiniteBurnDraft:
    """`scenario` with every impulse that names a thruster flown as an arc of it: the same entry's name, the thruster's
    thrust along the impulse's law (whose axes now turn with the motion), its duration free. Each burn lasts until it
    has the energy its impulse gave, gravity losses included, and lies about the impulse so that the orbit it reaches
    points where the impulse's did. Its time is taken from the entries beside it, a coast's duration or a control
    point's place and epoch on its orbit. A burn that turns the orbital momentum over keeps the impulse's direction in
    ICRF's axes, as those of its state would turn over with it. The problem stays as it is: its names still hold.

    Best from a solved impulsive scenario (`solution.scenario`). An objective or a constraint of `delta_v` is refused,
    as it counts impulses alone: the final mass (`maximise mass @ CONTROL`) is the same wish for both. An impulse that
    only drops mass stays; one without a thruster is an error, as its burn has no duration, and so is a burn whose
    thrust is too low to reach the impulse's orbit at all.

    The impulses named in `keep` stay impulses as they are, with or without a thruster: another vehicle's burns
    (the launcher's injection), which the spacecraft's engine does not fly."""
    universe, trajectory, problem = scenario.universe, scenario.trajectory, scenario.problem
    if problem is not None:
        _refuse_delta_v(problem)
    craft = next((s for s in universe.spacecraft if s.name == trajectory.spacecraft), None)
    if craft is None:
        raise ValueError("finite_burns: a burn is a spacecraft's thruster's, and the trajectory has no spacecraft")
    thrusters = {t.name: t for t in craft.thrusters}
    names = {entry.name for entry in trajectory.timeline if entry.type == "impulse" and entry.delta_v is not None}
    if unknown := [name for name in keep if name not in names]:
        raise ValueError(
            f"finite_burns: keep names {', '.join(unknown)}, and the trajectory's impulses with a delta v are "
            f"{', '.join(sorted(names)) or 'none'}"
        )
    impulses = {}
    for k, entry in enumerate(trajectory.timeline):
        if entry.type == "impulse" and entry.delta_v is not None and entry.name not in keep:
            if entry.thruster is None:
                raise ValueError(f"finite_burns: {entry.name} names no thruster: what it burns with is not known")
            impulses[k] = thrusters[entry.thruster]
    if not impulses:
        raise ValueError("finite_burns: the trajectory has no impulse with a delta v" + (" to fly" if keep else ""))

    sizer = _Sizer(universe, trajectory)
    entries = list(trajectory.timeline)
    burns: dict[int, Burn] = {}
    # In each chain's order of flight, as a burn's mass is what the burns before it left.
    forward = [k for k in impulses if sizer.flown[entries[k].name].direction == "forward"]
    for ks, step in ((forward, 1), (sorted(set(impulses) - set(forward), reverse=True), -1)):
        shift, chain = 0.0, None
        for k in ks:
            entry, thruster = trajectory.timeline[k], impulses[k]
            states = [j for j, e in enumerate(entries) if e.type == "control" and (k - j) * step > 0]
            start = max(states, key=lambda j: j * step)  # the control point the chain is flown from
            shift, chain = (shift if start == chain else 0.0), start
            exhaust = _STANDARD_GRAVITY * thruster.specific_impulse.value
            sized = sizer.size(k, exhaust, thruster.thrust.value, shift)
            arc = sizer.flown[entry.name]
            shift = sized.mass_after - arc.end.mass if step == 1 else sized.mass_before - arc.start.mass
            delta_v = entry.delta_v.value
            burns[k] = Burn(
                entry.name, entry.thruster, delta_v, sized.duration, sized.mass_before, sized.mass_after,
                sizer.turns_over(k),
            )  # fmt: skip
            known = round(sized.known_side, 3)  # to the millisecond, so that a moved epoch is written plain
            for j, by in ((k - step, known), (k + step, round(sized.duration - sized.known_side, 3))):
                if 0 <= j < len(entries) and entries[j].type == "flight":
                    entries[j] = _shortened(entries[j], by, entry.name)
                elif 0 <= j < len(entries) and entries[j].type == "control" and by != 0.0:
                    entries[j] = sizer.moved(k, by if j > k else -by, j > k)
                    beyond = 2 * j - k  # the coast on the control point's other side meets it as much nearer
                    if 0 <= beyond < len(entries) and entries[beyond].type == "flight":
                        entries[beyond] = _shortened(entries[beyond], by, entry.name)
            scale = entry.delta_v.scale
            if scale is not None and delta_v > 0.0:
                scale = float(f"{sized.duration * scale / delta_v:.2g}")
            entries[k] = Arc(
                entry.name,
                sizer.dynamics(k),
                EndCondition(duration=tj.free(sized.duration, min=0.0, scale=scale)),
                thrust=ArcThrust(thruster=entry.thruster, law=sizer.law(k)),
            )
    made = [burns[k] for k in sorted(burns)]
    finite = Trajectory(name=f"{trajectory.name}-finite", spacecraft=trajectory.spacecraft, timeline=entries)
    return FiniteBurnDraft(
        universe=universe,
        trajectory_text=_text(finite, made, thrusters),
        problem_text=readable((problem if problem is not None else Problem(name=finite.name)).write()),
        burns=tuple(made),
    )


def _text(trajectory: Trajectory, burns: list[Burn], thrusters: dict) -> str:
    """The trajectory's document, with each burn's note above it."""
    text = readable(trajectory.write(), guess=True)
    for b in burns:
        thrust = thrusters[b.thruster].thrust.value * 1e3
        note = (
            f"  # {b.delta_v * 1e3:.1f} m/s as an impulse: {b.duration:.1f} s at {thrust:.6g} N, from "
            f"{b.mass_before:.1f} to {b.mass_after:.1f} kg.\n"
        )
        if b.turned_over:
            note += "  # It turns the orbital momentum over: its direction is in ICRF, the impulse's.\n"
        text = text.replace(f"  - name: {b.name}\n", note + f"  - name: {b.name}\n", 1)
    return (
        "# A first guess by lunorbit.problem.finite_burns, to review and to solve: the impulses of a trajectory made\n"
        "# arcs of their thrusters, each to the orbit its impulse reached. A value with bounds or a scale is free.\n"
        + text
    )
