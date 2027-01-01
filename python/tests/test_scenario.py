# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The scenario documents' classes (spec 0032 increment 3.8; lunorbit.universe, lunorbit.trajectory): the universe's and
the trajectory's classes from their field tables, their files, the arcs' plan, and the flight with its partials; the C++
tests' documents through Python."""

import math
import os
import pathlib
import unittest

import numpy as np

import lunorbit
from lunorbit import problem as pb
from lunorbit.orbits import AsymptoteOrbit, CartesianOrbit, KeplerianOrbit
from lunorbit.universe import Axes, Station, Universe
from lunorbit.trajectory import (
    Adjustable, AlongTrackLaw, Arc, ArcEvent, ArcThrust, Control, CostateNode, CostatesLaw, EndCondition, free,
    Impulse, SphericalLaw, TimelineList, Trajectory,
)

DAY = 86400.0
SOURCE = pathlib.Path(os.environ.get("LUNORBIT_SOURCE_DIR", pathlib.Path(__file__).resolve().parents[2]))
SPK = pathlib.Path(os.environ.get("LUNORBIT_DE432S", SOURCE / "oracle" / "cache" / "de432s.bsp"))
G0 = 9.80665e-3  # km/s^2

# The C++ tests' universe and trajectories (test_trajectory_config.cpp).
EARTH = """schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
  - name: Moon
    gm: 4902.8 km^3/s^2
  - name: Sun
    gm: 1.32712440018e11 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 46 mN
        specific_impulse: = 1300 s in (1200 s, 1400 s)
  - name: other
    thrusters:
      - name: ion
        thrust: 20 mN
        specific_impulse: 3000 s
dynamics:
  - name: full
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
      - type: third_body
        body: Sun
  - name: lunar
    center: Moon
    forces:
      - type: point_mass
        body: Moon
"""

INJECTION = """  - name: injection
    type: control
    epoch: 2030-03-01T00:00:00 TDB
    mass: 1042 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 6878 km
      eccentricity: 0.001
      inclination: 53 deg
      node: {node}
      argument_of_perigee: 0 deg
      true_anomaly: 0 deg
"""

RAISE = (
    """schema_version: 2
kind: trajectory
name: raise
spacecraft: sat

timeline:
"""
    + INJECTION.format(node="0 deg in (-180 deg, 180 deg)")
    + """  - name: coast
    dynamics: full
    end: apogee

  - name: raise
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
      fraction: = 80 % in (5 %, 100 %)
      axes: icrf
    end: 150 d in (90 d, 240 d) | 10 d
"""
)

TWO_ENDED = (
    """schema_version: 2
kind: trajectory
name: two-ended
spacecraft: sat

timeline:
"""
    + INJECTION.format(node="0 deg")
    + """  - name: climb
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 60 d in (30 d, 90 d)

  - name: meet
    type: match
  - name: drift
    dynamics: full
    end: 20 d

  - name: approach
    dynamics: full
    thrust:
      thruster: hall
      law: along_track
    end: 30 d
  - name: slot
    type: control
    epoch: ~2030-05-20T00:00:00 TDB
    mass: ~950 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7178 km
      eccentricity: 0.001
      inclination: 53 deg
      node: 0 deg
      argument_of_perigee: 0 deg
      true_anomaly: ~0 deg
"""
)

# A universe of J2 alone for the flights (no ephemerides), as test_trajectory_partials.cpp's.
J2 = """schema_version: 1
kind: universe
name: earth
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
    radius: 6378.1363 km
    j2: 1.0826359e-3
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: ~1 N
        specific_impulse: 1500 s
dynamics:
  - name: j2
    center: Earth
    forces:
      - type: point_mass
        body: Earth
      - type: zonal_j2
        body: Earth
"""

# A day's coast alone, for the same flight by a model of the dynamics.
COAST_ALONE = """schema_version: 2
kind: trajectory
name: coast
spacecraft: sat
timeline:
  - name: start
    type: control
    epoch: {epoch}
    mass: 1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: 7000 km
      eccentricity: 0.01
      inclination: 51 deg
      node: 10 deg
      argument_of_perigee: 20 deg
      true_anomaly: 30 deg
  - name: coast
    dynamics: j2
    end: 1 d
"""

# A thrust arc with a spherical law and a fraction, then a coast until apogee; free: the start's epoch, mass and
# semi-major axis, the law's angles, the duration and the thruster's thrust.
FLIGHT = """schema_version: 2
kind: trajectory
name: t
spacecraft: sat
timeline:
  - name: injection
    type: control
    epoch: ~2030-03-01T00:00:00 TDB
    mass: ~1000 kg
    orbit:
      type: keplerian
      center: Earth
      frame: icrf
      semi_major_axis: ~7000 km
      eccentricity: 0.01
      inclination: 53 deg
      node: 10 deg
      argument_of_perigee: 20 deg
      true_anomaly: 30 deg
  - name: raise
    dynamics: j2
    thrust:
      thruster: hall
      law:
        type: spherical
        frame: rtn
        in_plane: ~0.3 rad
        out_of_plane: ~0.1 rad
      fraction: = 70 %
      axes: icrf
    end: ~3 h
  - name: coast
    dynamics: j2
    end: apogee
"""


def earth():
    return Universe.read(EARTH, file="earth.yaml").resolved()


def j2():
    return Universe.read(J2, file="j2.yaml").resolved()


class Documents(unittest.TestCase):
    def test_universe(self):
        u = earth()
        self.assertEqual(u.name, "earth")
        self.assertEqual([b.name for b in u.bodies], ["Earth", "Moon", "Sun"])
        self.assertEqual(u.bodies[0].gm, 398600.4415)
        self.assertEqual(u.bodies[0].naif_id, 399)
        hall = u.spacecraft[0].thrusters[0]
        self.assertEqual(hall.name, "hall")
        self.assertAlmostEqual(hall.thrust.value, 46e-6, delta=1e-20)  # kN
        self.assertFalse(hall.thrust.free)
        isp = hall.specific_impulse
        self.assertEqual((isp.value, isp.free, isp.min, isp.max), (1300.0, False, 1200.0, 1400.0))
        self.assertEqual(u.dynamics[1].center, "Moon")
        self.assertEqual(len(u.dynamics[0].forces), 3)
        self.assertIn('"const": "universe"', Universe.schema())
        # Written and read back: the same description.
        self.assertEqual(Universe.read(u.write()), u)

    def test_a_dynamics_as_a_model(self):
        """Spec 0032 section 5.3 in Python: a universe's dynamics as the model of what takes one."""
        u = j2()
        d = u.model_description("j2")
        self.assertEqual(d.dynamics.center, "Earth")
        self.assertEqual(len(d.dynamics.forces), 2)
        self.assertIsNone(d.spacecraft)
        crafted = u.model_description("j2", spacecraft="sat", mass=1200.0)
        self.assertEqual(crafted.spacecraft.mass, 1200.0)
        self.assertEqual([t.name for t in crafted.spacecraft.thrusters], ["hall"])
        with self.assertRaisesRegex(lunorbit.Error, "no dynamics named 'j3' .defined: j2."):
            u.model_description("j3")
        # The model flies as the scenario's arc in that dynamics does: a day's coast, both DOP853 at one tolerance.
        t0 = lunorbit.Epoch("2030-03-01T00:00:00 TDB")
        coast = COAST_ALONE.format(epoch=t0)
        flight = Trajectory.read(coast, u, file="coast.yaml").fly(u, rtol=1e-12, atol=1e-12, dense=False)
        arc = flight.arcs[0]
        x0 = np.asarray(arc.start.x)
        end = lunorbit.model.propagate(d.build(), t0, x0, t0 + DAY, rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(end.state(t0 + DAY), np.asarray(arc.end.x), rtol=0.0, atol=1e-7)

    def test_a_dynamics_model(self):
        """Spec 0042 section 4.5, part 5: the model of a universe's dynamics, the one its flights fly in."""
        u = j2()
        model = u.model("j2")
        self.assertIsInstance(model, lunorbit.model.Model)
        self.assertEqual(model.parameter_names, [])
        # The universe keeps its models: a second call gives the same one, and one dynamics need not be named.
        self.assertIs(u.model("j2"), model)
        self.assertIs(u.model(), model)
        with self.assertRaisesRegex(lunorbit.Error, "no dynamics named 'j3' .defined: j2."):
            u.model("j3")
        with self.assertRaises(TypeError):
            u.model("j2", "sat")  # the options by keyword alone
        # A flight's arc in that dynamics and the model's own propagation from the arc's start: the same bits.
        t0 = lunorbit.Epoch("2030-03-01T00:00:00 TDB")
        coast = COAST_ALONE.format(epoch=t0)
        flight = Trajectory.read(coast, u, file="coast.yaml").fly(u, rtol=1e-12, atol=1e-12, dense=False)
        arc = flight.arcs[0]
        end = lunorbit.model.propagate(model, t0, np.asarray(arc.start.x), t0 + DAY, rtol=1e-12, atol=1e-12)
        np.testing.assert_array_equal(end.x, np.asarray(arc.end.x))
        # A dynamics with drag or radiation pressure flies a mass: the model has the parameter, at the mass given.
        orbit = Universe.load(SOURCE / "examples" / "scenario" / "orbit" / "universe.yaml")
        with self.assertRaisesRegex(lunorbit.Error, "model: the mass acts in the dynamics 'leo' .*: give mass="):
            orbit.model()
        leo = orbit.model(mass=150.0)
        self.assertEqual(leo.parameter_names, ["Cd", "mass"])
        self.assertEqual(list(leo.parameters), [2.2, 150.0])
        self.assertIs(orbit.model("leo", spacecraft="sat", mass=150.0), leo)
        self.assertIsNot(orbit.model(mass=151.0), leo)
        # A universe without a spacecraft: the dynamics' model alone, where no term has a mass.
        bare = u.copy()
        bare.spacecraft = []
        alone = bare.model("j2")
        self.assertIs(bare.model(), alone)
        self.assertEqual(alone.description, model.description)
        again = lunorbit.model.propagate(alone, t0, np.asarray(arc.start.x), t0 + DAY, rtol=1e-12, atol=1e-12)
        np.testing.assert_array_equal(again.x, end.x)
        with self.assertRaisesRegex(lunorbit.Error, "no spacecraft named 'sat' .none defined."):
            bare.model("j2", spacecraft="sat")
        drag = orbit.copy()
        drag.spacecraft = []
        with self.assertRaisesRegex(lunorbit.Error, "model: the mass acts in the dynamics 'leo' .*no spacecraft"):
            drag.model(mass=150.0)

    def test_trajectory(self):
        u = earth()
        t = Trajectory.read(RAISE, u, file="raise.yaml")
        self.assertEqual(t.spacecraft, "sat")
        injection, coast, raise_ = t.timeline
        self.assertEqual((injection.name, injection.type), ("injection", "control"))
        self.assertEqual((coast.name, coast.type, coast.dynamics), ("coast", "flight", "full"))
        self.assertEqual(coast.end, EndCondition("apogee"))
        self.assertEqual(coast.end.event, ArcEvent("apogee"))
        self.assertEqual(coast.end.event.event, "apogee")
        self.assertIsNone(coast.end.duration)
        self.assertIsNone(coast.epoch)
        self.assertEqual(injection.epoch.value, lunorbit.Epoch("2030-03-01T00:00:00 TDB"))
        self.assertEqual(injection.mass.value, 1042.0)
        orbit = injection.orbit
        self.assertIsInstance(orbit, KeplerianOrbit)
        self.assertEqual((orbit.center, orbit.frame), ("Earth", "icrf"))
        self.assertEqual(orbit.semi_major_axis, Adjustable(6878.0))
        self.assertEqual(orbit.inclination.value, lunorbit.quantity("53 deg", "rad"))
        self.assertTrue(orbit.node.free)
        half_turn = lunorbit.quantity("180 deg", "rad")
        self.assertEqual((orbit.node.min, orbit.node.max), (-half_turn, half_turn))
        self.assertEqual(raise_.thrust.thruster, "hall")
        self.assertIsInstance(raise_.thrust.law, AlongTrackLaw)
        self.assertEqual(raise_.thrust.fraction, Adjustable(0.8, min=0.05, max=1.0))
        self.assertEqual(
            raise_.end.duration, Adjustable(150 * DAY, free=True, min=90 * DAY, max=240 * DAY, scale=10 * DAY)
        )
        self.assertEqual(raise_.end.line(), "12960000 s in (7776000 s, 20736000 s) | 864000 s")  # internal units
        self.assertIn('"const": "trajectory"', Trajectory.schema())
        # Written and read back, as text and as a dictionary.
        written = t.write()
        self.assertEqual(Trajectory.read(written, u), t)
        self.assertEqual(Trajectory.read(written, u).write(), written)
        self.assertEqual(Trajectory.from_dict(t.to_dict()), t)

    def test_built_in_code(self):
        # The raise built in Python: the same description as the document's.
        u = earth()
        injection = Control(
            "injection",
            lunorbit.Epoch("2030-03-01T00:00:00 TDB"),
            1042.0,
            KeplerianOrbit(
                center="Earth",
                frame="icrf",
                semi_major_axis=6878.0,
                eccentricity=0.001,
                inclination=lunorbit.quantity("53 deg", "rad"),
                node=Adjustable(
                    0.0, free=True, min=lunorbit.quantity("-180 deg", "rad"), max=lunorbit.quantity("180 deg", "rad")
                ),
                argument_of_perigee=0.0,
                true_anomaly=0.0,
            ),
        )
        t = Trajectory(
            name="raise",
            spacecraft="sat",
            timeline=TimelineList(
                [
                    injection,
                    Arc("coast", "full", "apogee"),
                    Arc(
                        "raise",
                        "full",
                        EndCondition(duration=free(150 * DAY, min=90 * DAY, max=240 * DAY, scale=10 * DAY)),
                        thrust=ArcThrust(
                            thruster="hall",
                            law=AlongTrackLaw(),
                            fraction=Adjustable(0.8, min=0.05, max=1.0),
                            axes="icrf",
                        ),
                    ),
                ]
            ),
        )
        self.assertEqual(t.check(u), [])
        self.assertEqual(t, Trajectory.read(RAISE, u))
        # Changed in place through the members; an end by its line.
        t.timeline[2].end = "100 d in (90 d, 240 d) | 10 d"
        t.timeline[2].thrust.law = SphericalLaw(frame="tnw", in_plane=0.1, out_of_plane=free(0.0))
        again = Trajectory.read(t.write(), u)
        self.assertEqual(again.timeline[2].end.duration.value, 100 * DAY)
        self.assertEqual(again.timeline[2].thrust.law.frame, "tnw")
        self.assertTrue(again.timeline[2].thrust.law.out_of_plane.free)
        # Spec 0041 section 2.6: the engine off in the shadow, at a threshold of the light.
        self.assertIsNone(again.timeline[2].thrust.eclipses)
        t.timeline[2].thrust.eclipses = "coast"
        t.timeline[2].thrust.light_threshold = 0.4
        again = Trajectory.read(t.write(), u)
        self.assertEqual((again.timeline[2].thrust.eclipses, again.timeline[2].thrust.light_threshold), ("coast", 0.4))
        # An end of each kind, and an epoch's line.
        self.assertEqual(EndCondition("2030-04-01T00:00:00 TDB").epoch.value, lunorbit.Epoch("2030-04-01T00:00:00 TDB"))
        self.assertEqual(EndCondition("ascending_node(icrf)").event, ArcEvent("ascending_node", axes="icrf"))
        self.assertEqual(repr(EndCondition("2 h")), "EndCondition('7200 s')")
        with self.assertRaises(TypeError):
            EndCondition("2 h", duration=Adjustable(7200.0))

    def test_costates_law(self):
        # Spec 0032 section 7.9: the averaged design's law, its nodes by their lines or by their values.
        text = FLIGHT.replace(
            """      law:
        type: spherical
        frame: rtn
        in_plane: ~0.3 rad
        out_of_plane: ~0.1 rad
""",
            """      law:
        type: costates
        axes: icrf
        nodes:
          - 1 0 0 0.2 0
          - ~ 1 -0.1 0.05 0.2 0
          - 1 0.02 0 0.1 0.1 | 0.5
""",
        )
        u = j2()
        t = Trajectory.read(text, u)
        law = t.timeline[1].thrust.law
        self.assertIsInstance(law, CostatesLaw)
        self.assertEqual(law.axes, "icrf")
        first, middle, last = law.nodes
        self.assertEqual(list(middle.value), [1.0, -0.1, 0.05, 0.2, 0.0])
        self.assertEqual((first.free, middle.free, last.free), (False, True, True))
        self.assertEqual((middle.scale, last.scale), (None, 0.5))
        self.assertEqual(middle.line(), "~ 1 -0.1 0.05 0.2 0")
        built = CostatesLaw(
            axes="icrf",
            nodes=["1 0 0 0.2 0", CostateNode(np.array([1.0, -0.1, 0.05, 0.2, 0.0]), free=True), "1 0.02 0 0.1 0.1 | 0.5"],
        )
        self.assertEqual(built, law)
        self.assertEqual(Trajectory.read(t.write(), u), t)
        self.assertEqual(Trajectory.from_dict(t.to_dict()), t)
        with self.assertRaises(lunorbit.Error):
            CostateNode("1 0 0 0.2")
        # Four unknowns a free node, about its direction as written, after the start's three; the flight's values, and
        # its partials (part (b)): the same values, the end moved by every node unknown.
        paths = [v.path for v in t.variables(u)]
        self.assertEqual(paths[3:11], [f"timeline.raise.thrust.law.nodes[{i}][{k}]" for i in (1, 2) for k in range(4)])
        flight = t.fly(u, dense=False)
        self.assertLess(flight.arcs[0].end.mass, 1000.0)
        with_partials = t.fly(u, partials=True, dense=False)
        self.assertEqual(with_partials.arcs[0].end.mass, flight.arcs[0].end.mass)
        self.assertTrue(np.all(np.abs(with_partials.arcs[0].end_partials[0:3, 3:11]).max(axis=0) > 0.0))

    def test_plan(self):
        t = Trajectory.read(TWO_ENDED, earth())
        plan = t.plan()
        self.assertEqual([a.direction for a in plan.arcs], ["forward", "backward", "backward"])
        self.assertEqual(plan.states, [0, 3])
        self.assertEqual([(c.direction, c.state, list(c.arcs)) for c in plan.chains],
                         [("forward", 0, [0]), ("backward", 3, [2, 1])])  # fmt: skip
        self.assertEqual([(m.boundary, m.forward_arc, m.backward_arc) for m in plan.meetings], [(1, 0, 1)])
        self.assertEqual([e.type for e in t.timeline], ["control", "flight", "match", "flight", "flight", "control"])

    def test_axes(self):
        # Spec 0032 section 7.1: the universe's named axes, a node's and a fraction's axes named explicitly.
        text = EARTH + """axes:
  - name: geo
    type: equator
    body: Earth
    epoch: 2030-03-01T00:00:00 TDB
  - name: date
    type: equator
    body: Earth
"""
        u = Universe.read(text)
        self.assertEqual([a.name for a in u.axes], ["geo", "date"])
        self.assertEqual((u.axes[0].type, u.axes[0].body), ("equator", "Earth"))
        self.assertEqual(u.axes[0].epoch, lunorbit.Epoch("2030-03-01T00:00:00 TDB"))
        self.assertIsNone(u.axes[1].epoch)
        self.assertEqual(Universe.read(u.write()), u)
        u.axes.append(Axes(name="other", body="Earth"))
        self.assertEqual(u.axes[2].type, "equator")
        t = Trajectory.read(RAISE.replace("end: apogee", "end: ascending_node(geo)"), u)
        self.assertEqual(t.timeline[1].end.event, ArcEvent("ascending_node", axes="geo"))
        self.assertEqual(repr(t.timeline[1].end.event), "ArcEvent('ascending_node', axes='geo', occurrence=1)")
        self.assertEqual(Trajectory.read(t.write(), u), t)
        # A node needs its axes, an apsis has none; a fraction needs them too.
        t.timeline[1].end = EndCondition(event=ArcEvent("ascending_node"))
        t.timeline[2].thrust.axes = "dat"
        messages = t.check(u)
        self.assertEqual(len(messages), 2)
        self.assertIn("a node is of an equator: name its axes", messages[0])
        self.assertIn("no Axes named 'dat' (defined: icrf, geo, date, other); did you mean 'date'?", messages[1])
        t.timeline[1].end = EndCondition(event=ArcEvent("apogee", axes="geo"))
        t.timeline[2].thrust.axes = None
        messages = t.check(u)
        self.assertEqual(len(messages), 2)
        self.assertIn("an apsis has no axes", messages[0])
        self.assertIn("a fraction's arcs are centred on the nodes of an equator", messages[1])

    def test_stations(self):
        # Spec 0032 section 9.3: ground stations in the universe; a station's look written STATION.FUNCTION.
        text = EARTH + """axes:
  - name: itrf
    type: body_fixed
    body: Earth
stations:
  - name: kiruna
    body: Earth
    axes: itrf
    latitude: 67.857 deg
    longitude: 20.964 deg
    height: 402 m
    horizon:
      - azimuth: 0 deg
        elevation: 3 deg
      - azimuth: 120 deg
        elevation: 10 deg
"""
        u = Universe.read(text)
        k = u.stations[0]
        self.assertEqual((k.name, k.body, k.axes, k.mask), ("kiruna", "Earth", "itrf", 0.0))
        self.assertAlmostEqual(k.latitude, math.radians(67.857), places=15)
        self.assertAlmostEqual(k.height, 0.402, places=15)
        self.assertEqual(len(k.horizon), 2)
        self.assertAlmostEqual(k.horizon[1].azimuth, math.radians(120.0), places=15)
        self.assertEqual(Universe.read(u.write()), u)
        u.stations.append(Station(name="other", body="Earth", axes="itrf", latitude=0.1, longitude=0.2))
        self.assertEqual([s.name for s in u.stations], ["kiruna", "other"])
        c = pb.Constraint.from_line("seen", "kiruna.above_mask >= 0 deg @ raise.end")
        self.assertEqual((c.function, c.station, c.body), ("above_mask", "kiruna", None))
        o = pb.Objective("maximise", "elevation", "raise.end", station="kiruna")
        self.assertEqual(o.line(), "maximise kiruna.elevation @ raise.end")
        self.assertEqual(pb.Objective.from_line(o.line()), o)

    def test_moon_axes(self):
        # Spec 0034 section 2.3: the universe's orientations and the Moon's axes with their model, a choice by name.
        text = EARTH + """orientations:
  - moon_pa_de440_200625.bpc
axes:
  - name: moon_me
    type: body_fixed
    body: Moon
    model: me
"""
        u = Universe.read(text)
        self.assertEqual(u.orientations, ["moon_pa_de440_200625.bpc"])
        self.assertEqual((u.axes[0].body, u.axes[0].model), ("Moon", "me"))
        self.assertEqual(Universe.read(u.write()), u)
        u.axes[0].model = "pa"
        self.assertIn("    model: pa\n", u.write())
        with self.assertRaises(TypeError) as e:
            Axes(name="a", type="equator", body="Moon", model="mee")
        self.assertIn("(one of: itrf, pa, me, iau); did you mean 'me'?", str(e.exception))

    def test_errors(self):
        u = earth()
        with self.assertRaises(lunorbit.Error) as e:
            Trajectory.read(RAISE.replace("thruster: hall", "thruster: hal"), u, file="t.yaml")
        self.assertIn("did you mean 'hall'?", str(e.exception))
        self.assertIn("t.yaml:", str(e.exception))
        # Every error, one a line.
        with self.assertRaises(lunorbit.Error) as e:
            text = RAISE.replace("spacecraft: sat", "spacecraft: sta").replace("end: apogee", "end: apoge")
            Trajectory.read(text, u)
        self.assertEqual(len(str(e.exception).splitlines()), 2)
        with self.assertRaises(TypeError) as e:
            SphericalLaw(frame="rnt")
        self.assertIn("unknown choice 'rnt' (one of: rtn, tnw, icrf); did you mean 'rtn'?", str(e.exception))
        t = Trajectory.read(RAISE, u)
        t.timeline[2].dynamics = "ful"
        messages = t.check(u)
        self.assertEqual(len(messages), 1)
        self.assertIn("did you mean 'full'?", messages[0])
        with self.assertRaises(lunorbit.Error):
            t.fly(u, dense=False)


class Flight(unittest.TestCase):
    def setUp(self):
        self.u = j2()
        self.t = Trajectory.read(FLIGHT, self.u, file="flight.yaml")

    def test_values(self):
        f = self.t.fly(self.u, dense=False)
        self.assertEqual(len(f.arcs), 2)
        raise_, coast = f.arcs
        self.assertEqual(raise_.direction, "forward")
        self.assertIsNone(raise_.end_partials)
        # The mass's line: the flow over the time on.
        flow = 1e-3 / (G0 * 1500.0)
        self.assertGreater(raise_.on_time, 0.0)
        self.assertLess(raise_.on_time, 3 * 3600.0)
        self.assertAlmostEqual(raise_.end.mass, 1000.0 - flow * raise_.on_time, delta=1e-9)
        self.assertEqual(coast.start.mass, raise_.end.mass)
        self.assertEqual(coast.end.mass, raise_.end.mass)
        self.assertEqual((raise_.end.epoch - raise_.start.epoch), 3 * 3600.0)
        # The coast ends at apogee: r . v = 0.
        x = np.asarray(coast.end.x)
        self.assertLess(abs(x[:3] @ x[3:]) / (np.linalg.norm(x[:3]) * np.linalg.norm(x[3:])), 1e-10)
        self.assertEqual(f.meetings, [])
        paths = [v.path for v in f.variables]
        self.assertEqual(
            paths,
            [
                "timeline.injection.epoch",
                "timeline.injection.mass",
                "timeline.injection.orbit.semi_major_axis",
                "timeline.raise.thrust.law.in_plane",
                "timeline.raise.thrust.law.out_of_plane",
                "timeline.raise.end",
                "spacecraft.sat.thrusters.hall.thrust",
            ],
        )
        self.assertEqual([v.path for v in self.t.variables(self.u)], paths)
        # The same bits on four threads.
        four = self.t.fly(self.u, threads=4, dense=False)
        self.assertTrue(np.array_equal(np.asarray(four.arcs[1].end.x), x))

    def test_cartesian(self):
        # Spec 0032 section 10.1: the raise's start as a Cartesian state in ICRF's axes flies the same bits; its
        # components free are variables by their paths.
        f = self.t.fly(self.u, dense=False)
        x = np.asarray(f.arcs[0].start.x)
        t = Trajectory.read(self.t.write(), self.u)
        t.timeline[0].orbit = CartesianOrbit(
            center="Earth",
            frame="icrf",
            x=free(float(x[0])),
            y=float(x[1]),
            z=float(x[2]),
            vx=float(x[3]),
            vy=float(x[4]),
            vz=float(x[5]),
        )
        self.assertIn("      type: cartesian\n", t.write())
        self.assertEqual(Trajectory.read(t.write(), self.u), t)
        g = t.fly(self.u, dense=False)
        self.assertTrue(np.array_equal(np.asarray(g.arcs[1].end.x), np.asarray(f.arcs[1].end.x)))
        self.assertIn("timeline.injection.orbit.x", [v.path for v in g.variables])

    def test_asymptote(self):
        # Spec 0036 section 2.2: the raise's start as an outgoing hyperbola about the Earth given by its asymptote (the
        # coast a duration: a hyperbola has no apogee). The flight starts at its periapsis with C3 the square of
        # v_infinity and the asymptote's direction the one given; its values free are variables by their paths.
        t = Trajectory.read(FLIGHT.replace("    end: apogee\n", "    end: 1 h\n"), self.u)
        rp, v_inf, mu = 7000.0, 1.2, 398600.4415
        ra, dec = lunorbit.quantity("40 deg", "rad"), lunorbit.quantity("-15 deg", "rad")
        t.timeline[0].orbit = AsymptoteOrbit(
            center="Earth",
            frame="icrf",
            direction="outgoing",
            periapsis_radius=rp,
            v_infinity=free(v_inf),
            right_ascension=ra,
            declination=dec,
            b_plane_angle=free(0.5),
            true_anomaly=0.0,
        )
        written = t.write()
        self.assertIn("      type: asymptote\n", written)
        self.assertIn("      direction: outgoing\n", written)
        self.assertEqual(Trajectory.read(written, self.u), t)
        f = t.fly(self.u, dense=False)
        x = np.asarray(f.arcs[0].start.x)
        r, v = x[:3], x[3:]
        self.assertAlmostEqual(np.linalg.norm(r), rp, delta=1e-9 * rp)
        self.assertLess(abs(r @ v) / (np.linalg.norm(r) * np.linalg.norm(v)), 1e-14)
        self.assertAlmostEqual(v @ v - 2.0 * mu / np.linalg.norm(r), v_inf**2, delta=1e-12)
        # The outgoing asymptote: S = -( 1/e ) P + ( sqrt( e^2 - 1 ) / e ) Q, P along r, Q along v at periapsis.
        e = 1.0 + rp * v_inf**2 / mu
        s = -r / np.linalg.norm(r) / e + np.sqrt(e * e - 1.0) / e * v / np.linalg.norm(v)
        given = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
        self.assertLess(np.linalg.norm(s - given), 1e-14)
        paths = [p.path for p in f.variables]
        self.assertIn("timeline.injection.orbit.v_infinity", paths)
        self.assertIn("timeline.injection.orbit.b_plane_angle", paths)
        self.assertNotIn("timeline.injection.orbit.periapsis_radius", paths)

    def test_partials(self):
        # The end's partials against central differences of the flight (each value moved through the description).
        f = self.t.fly(self.u, partials=True, dense=False)
        n = len(f.variables)
        end = f.arcs[1].end_partials
        self.assertEqual(end.shape, (8, n))

        def moved(j, h):
            t = self.t.copy()
            start, arc = t.timeline[0], t.timeline[1]
            law = arc.thrust.law
            if j == 0:
                start.epoch.value = start.epoch.value + h
            elif j == 1:
                start.mass.value += h
            elif j == 2:
                start.orbit.semi_major_axis.value += h
            elif j == 3:
                law.in_plane.value += h
            elif j == 4:
                law.out_of_plane.value += h
            elif j == 5:
                end = arc.end
                duration = end.duration
                duration.value += h
                end.duration = duration
            u = self.u.copy()
            if j == 6:
                u.spacecraft[0].thrusters[0].thrust.value += h
            return u, t

        steps = [1.0, 1e-2, 1e-2, 1e-4, 1e-4, 1.0, 1e-7]
        weights = np.array([1, 1, 1, 1e3, 1e3, 1e3, 1, 1])  # km, km/s, kg, s
        for j, h in enumerate(steps):
            u_plus, t_plus = moved(j, h)
            u_minus, t_minus = moved(j, -h)
            fd = (ends_of(u_plus, t_plus) - ends_of(u_minus, t_minus)) / (2 * h)
            an = end[:, j]
            size = np.max(np.abs(weights * an))
            error = np.max(np.abs(weights * (fd - an)))
            with self.subTest(path=f.variables[j].path):
                self.assertLess(error, 1e-6 * size + 1e-9 / h)

    def test_impulse(self):
        # Spec 0032 section 7.3: an impulse, an arc of its own, between the raise and the coast.
        t = self.t.copy()
        t.timeline.insert(2, Impulse("burn", delta_v=free(0.01), law=AlongTrackLaw(), thruster="hall"))
        self.assertEqual(t.check(self.u), [])
        self.assertEqual(t.timeline[2].type, "impulse")
        self.assertEqual(t.timeline[2].dynamics, "")
        self.assertEqual(Trajectory.read(t.write(), self.u), t)
        f = t.fly(self.u, partials=True, dense=False)
        burn = f.arcs[1]
        self.assertEqual(burn.end.epoch, burn.start.epoch)
        dv = np.asarray(burn.end.x)[3:] - np.asarray(burn.start.x)[3:]
        self.assertAlmostEqual(np.linalg.norm(dv), 0.01, delta=1e-15)
        self.assertAlmostEqual(burn.end.mass, burn.start.mass * math.exp(-0.01 / (G0 * 1500.0)), delta=1e-12)
        paths = [v.path for v in f.variables]
        self.assertIn("timeline.burn.delta_v", paths)
        # The velocity after it by delta_v: the burn's direction.
        column = burn.end_partials[3:6, paths.index("timeline.burn.delta_v")]
        self.assertLess(np.linalg.norm(column - dv / 0.01), 1e-12)
        # An impulse refuses an end.
        t.timeline[2].end = "1 s"
        self.assertIn("an impulse is an instant: no end", t.check(self.u)[0])

    def test_devices(self):
        cpu = self.t.fly(self.u, partials=True, threads=2, dense=False)
        batch = self.t.fly(self.u, partials=True, threads=2, device="cpu-batch", dense=False)
        for a, b in zip(cpu.arcs, batch.arcs):
            self.assertTrue(np.array_equal(a.end_partials, b.end_partials))
        with self.assertRaises(lunorbit.Error):
            self.t.fly(self.u, partials=True, device="tpu", dense=False)
        if lunorbit.cuda and lunorbit.cuda_devices():
            gpu = self.t.fly(self.u, partials=True, device="gpu", dense=False)
            for a, b in zip(cpu.arcs, gpu.arcs):
                self.assertTrue(np.array_equal(a.end_partials, b.end_partials))
        elif not lunorbit.cuda:
            with self.assertRaises(lunorbit.Error):
                self.t.fly(self.u, partials=True, device="gpu", dense=False)


def ends_of(u, t):
    e = t.fly(u, dense=False).arcs[1].end
    return np.concatenate([np.asarray(e.x), [e.mass, e.epoch - lunorbit.Epoch("2030-03-01T00:00:00 TDB")]])


# Spec 0032 section 10.3: the Earth and the Moon's axes, a dynamics about the Earth with the Moon's pull.
EARTH_MOON = """schema_version: 1
kind: universe
name: earth-moon
ephemerides:
  - {spk}
bodies:
  - name: Earth
    gm: 398600.4415 km^3/s^2
  - name: Moon
    gm: 4902.800066 km^3/s^2
spacecraft:
  - name: sat
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: lunar
    center: Earth
    span:
      start: 2026-01-01T00:00:00 TDB
      end: 2026-01-15T00:00:00 TDB
    forces:
      - type: point_mass
        body: Earth
      - type: third_body
        body: Moon
"""


class RotatingAxes(unittest.TestCase):
    def test_at_rest(self):
        # A state at rest in the Earth and the Moon's axes at the Moon's mean distance turns with them: its distance
        # kept, its inertial speed the axes' turn times the distance (2.66e-6 rad/s on average; the Moon is near its
        # perigee on 2026-01-03, 3.0e-6).
        u = Universe.read(EARTH_MOON.format(spk=SPK), file="earth-moon.yaml").resolved()
        self.assertEqual((u.axes[0].type, u.axes[0].body, u.axes[0].secondary), ("rotating", "Earth", "Moon"))
        t = Trajectory(
            name="rest",
            spacecraft="sat",
            timeline=[
                Control(
                    "rest",
                    lunorbit.Epoch("2026-01-03T00:00:00 TDB"),
                    1000.0,
                    CartesianOrbit(
                        center="Earth", frame="earth_moon", x=384400.0, y=0.0, z=0.0, vx=0.0, vy=0.0, vz=0.0
                    ),
                ),
                Arc("coast", "lunar", EndCondition(duration=0.0)),
            ],
        )
        self.assertEqual(Trajectory.read(t.write(), u), t)
        x = np.asarray(t.fly(u, dense=False).arcs[0].start.x)
        self.assertAlmostEqual(float(np.linalg.norm(x[:3])), 384400.0, delta=1e-9)
        speed = float(np.linalg.norm(x[3:]))
        self.assertGreater(speed, 0.9)
        self.assertLess(speed, 1.2)



class FunctionEvents(unittest.TestCase):
    # Spec 0032 section 10.6: an arc until a function reaches a value, by its line or by keywords.
    def test_forms(self):
        e = ArcEvent("Moon.radial_velocity = 0 km/s rising")
        self.assertEqual(
            (e.event, e.function, e.body, e.axes, e.value, e.direction, e.occurrence),
            ("function", "radial_velocity", "Moon", None, 0.0, "rising", 1),
        )
        self.assertEqual(
            e, ArcEvent("function", function="radial_velocity", body="Moon", value=0.0, direction="rising")
        )
        self.assertEqual(e, ArcEvent.from_line("Moon.radial_velocity = 0 km/s rising"))
        self.assertEqual(e.line(), "Moon.radial_velocity = 0 km/s rising")
        self.assertEqual(repr(e), "ArcEvent('Moon.radial_velocity = 0 km/s rising', occurrence=1)")
        # The value in the function's internal unit; the n-th occurrence has no line.
        y = ArcEvent("Earth.y(earth_moon) = 1000 m falling", occurrence=2)
        self.assertEqual(
            (y.function, y.axes, y.value, y.direction, y.occurrence), ("y", "earth_moon", 1.0, "falling", 2)
        )
        self.assertIsNone(y.line())
        self.assertEqual(repr(y), "ArcEvent('Earth.y(earth_moon) = 1 km falling', occurrence=2)")
        # The events of section 2.2 as before, by name or line.
        self.assertEqual(ArcEvent("ascending_node(geo)"), ArcEvent("ascending_node", axes="geo"))
        self.assertEqual(ArcEvent("apogee").line(), "apogee")
        # Errors: the line's, located; keywords that do not fit the event.
        with self.assertRaises(lunorbit.Error) as raised:
            ArcEvent("Earth.radius = 7000")
        self.assertIn(
            "ArcEvent 'Earth.radius = 7000': at 16: '7000' needs a unit of length (km)", str(raised.exception)
        )
        with self.assertRaises(lunorbit.Error) as raised:
            ArcEvent("apogee", value=1.0)
        self.assertIn("only a function's event has a function", str(raised.exception))
        with self.assertRaises(lunorbit.Error) as raised:
            ArcEvent("function", function="radius")
        self.assertIn("a function's event names its function and its value", str(raised.exception))

    def test_flight(self):
        # A string where an ArcEvent is expected is read as its line: the perigee by the radial velocity's zero rising
        # is the perigee's own event, and the document writes the line back.
        u = Universe.read(EARTH_MOON.format(spk=SPK), file="earth-moon.yaml").resolved()

        def coast(until):
            return Trajectory(
                name="coast",
                spacecraft="sat",
                timeline=[
                    Control(
                        "start",
                        lunorbit.Epoch("2026-01-03T00:00:00 TDB"),
                        1000.0,
                        KeplerianOrbit(
                            center="Earth",
                            frame="icrf",
                            semi_major_axis=7000.0,
                            eccentricity=0.1,
                            inclination=math.radians(30.0),
                            node=math.radians(20.0),
                            argument_of_perigee=math.radians(40.0),
                            true_anomaly=math.radians(90.0),
                        ),
                    ),
                    Arc("coast", "lunar", EndCondition(event=until)),
                ],
            )

        reached = coast("Earth.radial_velocity = 0 km/s rising")
        self.assertEqual(reached.timeline[1].end.event.function, "radial_velocity")
        text = reached.write()
        self.assertIn("end: Earth.radial_velocity = 0 km/s rising\n", text)
        self.assertEqual(Trajectory.read(text, u), reached)
        at = reached.fly(u, dense=False).arcs[0].end.epoch
        perigee = coast("perigee").fly(u, dense=False).arcs[0].end.epoch
        self.assertLess(abs(at - perigee), 1e-6)



class ThreeBody(unittest.TestCase):
    # Spec 0032 section 11.2: the universe's cr3bp and bicircular force types, about the Earth-Moon barycentre.
    UNIVERSE = """schema_version: 1
kind: universe
name: three-body
bodies:
  - name: Earth
    gm: 398600.43550702266 km^3/s^2
  - name: Moon
    gm: 4902.8001184575496 km^3/s^2
  - name: Sun
    gm: 1.3271244004127942e11 km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
dynamics:
  - name: cr3bp
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: 389703 km
        epoch: 2026-01-01T00:00:00 TDB
  - name: bcm
    center: EMB
    forces:
      - type: bicircular
        body: Earth
        secondary: Moon
        distance: 389703 km
        epoch: 2026-01-01T00:00:00 TDB
        sun: Sun
        sun_distance: 149597870.7 km
        sun_angle: 40 deg
"""

    def test_read(self):
        u = Universe.read(self.UNIVERSE).resolved()
        cr3bp = u.dynamics[0].forces[0]
        self.assertIsInstance(cr3bp, lunorbit.universe.CircularThreeBody)
        self.assertEqual((cr3bp.body, cr3bp.secondary, cr3bp.distance), ("Earth", "Moon", 389703.0))
        self.assertEqual(cr3bp.epoch, lunorbit.Epoch("2026-01-01T00:00:00 TDB"))
        self.assertEqual(
            cr3bp,
            lunorbit.universe.CircularThreeBody(
                body="Earth", secondary="Moon", distance=389703.0, epoch=lunorbit.Epoch("2026-01-01T00:00:00 TDB")
            ),
        )
        bcm = u.dynamics[1].forces[0]
        self.assertIsInstance(bcm, lunorbit.universe.Bicircular)
        self.assertEqual(bcm.sun, "Sun")
        self.assertAlmostEqual(bcm.sun_angle, math.radians(40.0), delta=1e-15)
        self.assertEqual(bcm.sun_distance, 149597870.7)
        self.assertEqual(lunorbit.universe.Bicircular().epoch, lunorbit.Epoch("2000-01-01T00:00:00 TDB"))
        self.assertEqual(Universe.read(u.write()), u)

    def test_flight(self):
        # A day near L2 in each model, about the barycentre in ICRF's axes; no ephemerides.
        u = Universe.read(self.UNIVERSE).resolved()
        ends = []
        for dynamics in ("cr3bp", "bcm"):
            t = Trajectory(
                name="day",
                spacecraft="probe",
                timeline=[
                    Control(
                        "start",
                        lunorbit.Epoch("2026-01-01T00:00:00 TDB"),
                        500.0,
                        CartesianOrbit(center="EMB", frame="icrf", x=455952.51, z=11691.09, vy=1.0175520563066605),
                    ),
                    Arc("day", dynamics, EndCondition(duration=Adjustable(DAY))),
                ],
            )
            ends.append(np.array(t.fly(u, dense=False).arcs[0].end.x))
        # The Sun's tide moves it by about a hundred kilometres in a day.
        self.assertTrue(30.0 < np.linalg.norm(ends[1][:3] - ends[0][:3]) < 300.0)

    # Spec 0032 section 11.5: JPL's L1 Lyapunov orbit (the Earth-Moon catalogue, C = 3.15001683280912) in JPL's units.
    LUNIT = 389703.264829278
    TUNIT = 382981.289129055
    MU = 1.215058560962404e-02
    JPL_X = 8.1596252146384562e-01 * LUNIT
    JPL_VY = 2.0722124749217649e-01 * LUNIT / TUNIT

    def lyapunov(self):
        gm = self.LUNIT**3 / self.TUNIT**2
        u = Universe.read(f"""schema_version: 1
kind: universe
name: jpl-earth-moon
bodies:
  - name: Earth
    gm: {(1.0 - self.MU) * gm!r} km^3/s^2
  - name: Moon
    gm: {self.MU * gm!r} km^3/s^2
  - name: EMB
    naif_id: 3
spacecraft:
  - name: probe
axes:
  - name: earth_moon
    type: rotating
    body: Earth
    secondary: Moon
dynamics:
  - name: cr3bp
    center: EMB
    forces:
      - type: cr3bp
        body: Earth
        secondary: Moon
        distance: {self.LUNIT!r} km
        epoch: 2026-01-01T00:00:00 TDB
""").resolved()
        t = Trajectory.read(f"""schema_version: 2
kind: trajectory
name: lyapunov
spacecraft: probe
timeline:
  - name: crossing
    type: control
    epoch: 2026-01-03T00:00:00 TDB
    mass: 500 kg
    orbit:
      type: cartesian
      center: EMB
      frame: earth_moon
      x: {self.JPL_X!r} km | 1000 km
      y: 0 km
      z: 0 km
      vx: 0 km/s
      vy: {self.JPL_VY!r} km/s | 0.01 km/s
      vz: 0 km/s
  - name: half
    dynamics: cr3bp
    end: EMB.y(earth_moon) = 0 km falling
""", u)
        p = pb.Problem.read("""schema_version: 1
kind: problem
name: lyapunov
constraints:
  perpendicular: EMB.vx(earth_moon) = 0 km/s @ half.end | 1e-12 km/s
""", u, t)
        return u, t, p

    def test_jacobian_and_linear_rows(self):
        # The family's member 100 km from JPL's along x: a linear row x - x0 = 100 km beside the perpendicular row.
        u, t, p = self.lyapunov()
        at = pb.solve(u, t, p, rtol=1e-13, atol=1e-13)
        self.assertTrue(at.met)
        self.assertEqual(at.jacobian.shape, (1, 2))
        x = "timeline.crossing.orbit.x"
        step = pb.LinearRow("step", [pb.LinearTerm(x, 1.0, reference=self.JPL_X)], value=100.0, tolerance=1e-9)
        self.assertEqual(step.terms[0].path, x)
        s = pb.solve(u, t, p, rtol=1e-13, atol=1e-13, linear=[step])
        self.assertTrue(s.met)
        self.assertEqual([r.name for r in s.rows], ["constraints.perpendicular", "step"])
        self.assertEqual(s.jacobian.shape, (2, 2))
        self.assertEqual(list(s.jacobian[1]), [1.0, 0.0])
        self.assertAlmostEqual(s.variable(x).value - self.JPL_X, 100.0, delta=1e-8)
        # The perpendicular row's partials as the solve's at JPL's member: the same row, a nearby orbit.
        self.assertLess(abs(s.jacobian[0, 1] / at.jacobian[0, 1] - 1.0), 0.1)
        with self.assertRaises(lunorbit.Error) as e:
            pb.solve(u, t, p, linear=[pb.LinearRow("step", [pb.LinearTerm("timeline.crossing.orbit.y", 1.0)])])
        self.assertIn("not one of the trajectory's free values", str(e.exception))


if __name__ == "__main__":
    unittest.main()
