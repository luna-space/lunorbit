# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Periodic orbits of the circular restricted three-body problem on the scenario documents (spec 0033).

Y1, the system: `System.of(universe, dynamics)` gives a three-body dynamics' units (1), `libration_points` and
`jacobi` (2), `linear_modes` (3), `lyapunov_guess` (4) and `halo_guess` (Richardson's, (8) to (12)). Y2, periodic
orbits: `catalogue` and `seed` (JPL's catalogue, a seed of each family in the wheel, section 3.5); `correct`
(section 4.1: half a revolution of an orbit symmetric about the x-z plane, or a whole one closed, for any other) gives a
`PeriodicOrbit`, `orbit_draft` the same problem as files to review first (4.5), `monodromy` its monodromy matrix
and `stability` its multipliers, stability indices (6) and Broucke's (alpha, beta) (7); `continue_family` follows its
family (4.3: pseudo-arclength or a natural parameter, the bifurcations and folds located), `out_of_plane` steps onto
the family that branches from a planar orbit, `write_family` and `read_family` keep a family as CSV (4.4). `fly` gives
a state flown for a time in the turning axes. Y4 (spec 0034 section 3): `to_ephemeris` places an orbit's revolutions
in a universe's ephemerides, (3) at each patch's epoch, and solves them as one trajectory of patches that meet
(`EphemerisOrbit`, its perilunes and apolunes). Spec 0036 section 6: `two_impulse_transfer` solves the least delta v
transfer between two circles, one about each body, from `lunorbit.orbits.patched_conic`'s guess (`Transfer`).

Everything flies in the engine: these functions build a trajectory and a problem (`lunorbit.problem`), solve them and
read the rows, the variables and the Jacobian; their own arithmetic is the units, the closed forms and NumPy's linear
algebra. States are in the turning axes about the barycentre, in km and km/s; nondimensional values are JPL's (lengths
in l*, times in t* = 1 / n, the primary at x = -mu and the secondary at 1 - mu), `System.to_nd` and `System.to_km`
between the two.
"""

from __future__ import annotations

import dataclasses
import functools
import math
import pathlib
import re
import textwrap
from collections.abc import Sequence

import numpy as np

from . import _patched_conic as conics
from . import problem as pb
from ._lunorbit import Epoch, Error
from ._lunorbit import trajectory as tj
from ._lunorbit._orbits import CartesianOrbit, KeplerianOrbit
from ._lunorbit.universe import Universe
from .problem import ScenarioDraft, readable
from ._lunorbit.trajectory import (
    Adjustable, AdjustableEpoch, Arc, ArcEvent, Control, EndCondition, fixed, Impulse, SphericalLaw, TimelineEntry,
    Trajectory,
)

__all__ = [
    "System",
    "LinearModes",
    "Guess",
    "PeriodicOrbit",
    "Stability",
    "NotConverged",
    "libration_points",
    "jacobi",
    "linear_modes",
    "lyapunov_guess",
    "Richardson",
    "richardson",
    "halo_guess",
    "Catalogue",
    "CatalogueFamily",
    "catalogue",
    "seed",
    "correct",
    "OrbitDraft",
    "orbit_draft",
    "periodic_orbit",
    "fly",
    "monodromy",
    "stability",
    "tangent",
    "continue_family",
    "Family",
    "Event",
    "out_of_plane",
    "write_family",
    "read_family",
    "FamilyTable",
    "Apsis",
    "EphemerisOrbit",
    "EphemerisDraft",
    "ephemeris_draft",
    "to_ephemeris",
    "ephemeris_orbit",
    "Transfer",
    "transfer_draft",
    "two_impulse_transfer",
]

_COMPONENTS = ("x", "y", "z", "vx", "vy", "vz")
_ARC = "half"
_REVOLUTION = "revolution"


class NotConverged(RuntimeError):
    """A correction that did not meet its rows: the solve's stop, iterations and rows are in the message."""

    def __init__(self, message: str, solution: pb.Solution | None = None):
        super().__init__(message)
        self.solution = solution


@dataclasses.dataclass(frozen=True)
class System:
    """A three-body dynamics of a universe and its units, (1): mu = mu2 / (mu1 + mu2), l* the bodies' distance, t* =
    1 / n. The states are in `axes` (turning with `primary` and `secondary`) about `center` (their barycentre); a
    trajectory flies in `dynamics` with `spacecraft`, from `epoch` (the bodies' circles'; the turning axes' dynamics
    does not depend on it)."""

    universe: Universe
    dynamics: str
    center: str
    axes: str
    primary: str
    secondary: str
    spacecraft: str
    epoch: Epoch
    mu: float
    length: float
    time: float

    @classmethod
    def of(cls, universe: Universe, dynamics: str | None = None, spacecraft: str | None = None) -> System:
        """The system of the universe's dynamics (its only one where it has one) whose force is `cr3bp` or
        `bicircular`; the axes are the universe's of `type: rotating` with that body and secondary, the spacecraft
        its only one unless named. Bodies without a gm are resolved from the universe's kernels. The system's own
        `universe` is that one without what the three-body problem has no use for, its data files above all, which
        every flight would read again: the other dynamics, the other axes, the stations."""
        if any(b.gm is None for b in universe.bodies):
            universe = universe.resolved()
        d = _named(universe.dynamics, dynamics, "dynamics")
        terms = [f for f in d.forces if type(f).__name__ in ("CircularThreeBody", "Bicircular")]
        if len(terms) != 1:
            raise ValueError(f"dynamics '{d.name}': no cr3bp or bicircular force: not a three-body dynamics")
        term = terms[0]
        pair = ("rotating", term.body, term.secondary)
        axes = [a for a in universe.axes if (a.type, a.body, a.secondary) == pair]
        if not axes:
            raise ValueError(
                f"dynamics '{d.name}': no axes turn with {term.body} and {term.secondary}: add axes of type rotating "
                f"with body {term.body} and secondary {term.secondary}"
            )
        craft = _craft(universe, spacecraft)
        gm = {b.name: b.gm for b in universe.bodies}
        mu1, mu2 = gm[term.body], gm[term.secondary]
        alone = universe.copy()
        alone.dynamics = [d]
        alone.axes = [a for a in universe.axes if a.type == "rotating"]
        alone.stations = []
        alone.constants, alone.ephemerides, alone.orientations, alone.earth_orientation = [], [], [], None
        return cls(
            universe=alone,
            dynamics=d.name,
            center=d.center,
            axes=axes[0].name,
            primary=term.body,
            secondary=term.secondary,
            spacecraft=craft,
            epoch=term.epoch,
            mu=mu2 / (mu1 + mu2),
            length=term.distance,
            time=math.sqrt(term.distance**3 / (mu1 + mu2)),
        )

    @property
    def speed(self) -> float:
        """l* / t* [km/s]."""
        return self.length / self.time

    def to_nd(self, state: Sequence[float]) -> np.ndarray:
        """A state in km and km/s, nondimensional: ( r / l*, v t* / l* )."""
        s = np.asarray(state, dtype=float)
        return np.concatenate([s[:3] / self.length, s[3:] / self.speed])

    def to_km(self, state: Sequence[float]) -> np.ndarray:
        """A nondimensional state in km and km/s."""
        s = np.asarray(state, dtype=float)
        return np.concatenate([s[:3] * self.length, s[3:] * self.speed])

    def libration_points(self) -> np.ndarray:
        """The five libration points (rows L1 to L5) in km."""
        return libration_points(self.mu) * self.length

    def jacobi(self, state: Sequence[float]) -> float:
        """C (2) of a state in km and km/s."""
        return jacobi(self.to_nd(state), self.mu)


def _named(items, name: str | None, what: str):
    if name is None:
        if len(items) != 1:
            raise ValueError(f"the universe has {len(items)} {what}: name one")
        return items[0]
    for item in items:
        if item.name == name:
            return item
    raise ValueError(f"{what} '{name}': not in the universe ({', '.join(i.name for i in items)})")


def _craft(universe: Universe, name: str | None) -> str:
    """The spacecraft's name, the universe's only one unless named: '' in a universe that has none."""
    return "" if name is None and not universe.spacecraft else _named(universe.spacecraft, name, "spacecraft").name


def _collinear(mu: float, x: float) -> float:
    """Newton's method on dOmega/dx = 0 on the x axis from x, to 1e-15."""
    for _ in range(50):
        r1 = x + mu
        r2 = x - 1.0 + mu
        f = x - (1.0 - mu) * r1 / abs(r1) ** 3 - mu * r2 / abs(r2) ** 3
        df = 1.0 + 2.0 * (1.0 - mu) / abs(r1) ** 3 + 2.0 * mu / abs(r2) ** 3
        step = f / df
        x -= step
        if abs(step) < 1e-15:
            break
    return x


def libration_points(mu: float) -> np.ndarray:
    """The five libration points of mass ratio mu, nondimensional (rows L1 to L5): the collinear ones by Newton's
    method from Szebehely's first approximations, L4 and L5 ( 1/2 - mu, +-sqrt( 3 ) / 2 )."""
    gamma = (mu / 3.0) ** (1.0 / 3.0)
    x1 = _collinear(mu, 1.0 - mu - gamma)
    x2 = _collinear(mu, 1.0 - mu + gamma)
    x3 = _collinear(mu, -mu - 1.0 + 7.0 * mu / 12.0)
    h = math.sqrt(3.0) / 2.0
    return np.array([[x1, 0.0, 0.0], [x2, 0.0, 0.0], [x3, 0.0, 0.0], [0.5 - mu, h, 0.0], [0.5 - mu, -h, 0.0]])


def jacobi(state: Sequence[float], mu: float) -> float:
    """C = 2 Omega - |v|^2 (2) of a nondimensional state; a position alone is at rest."""
    s = np.asarray(state, dtype=float)
    x, y, z = s[:3]
    r1 = math.sqrt((x + mu) ** 2 + y**2 + z**2)
    r2 = math.sqrt((x - 1.0 + mu) ** 2 + y**2 + z**2)
    v2 = float(s[3:6] @ s[3:6]) if s.size == 6 else 0.0
    return x**2 + y**2 + 2.0 * (1.0 - mu) / r1 + 2.0 * mu / r2 - v2


@dataclasses.dataclass(frozen=True)
class LinearModes:
    """The linearised motion at a collinear point (3): its x, c2, the in-plane exponent lambda and frequency omega_p,
    the vertical frequency omega_v, and kappa, y's amplitude over x's in the planar periodic solution (4)."""

    point: int
    x: float
    c2: float
    exponent: float
    in_plane: float
    vertical: float
    kappa: float

    @property
    def period(self) -> float:
        """The planar linear period 2 pi / omega_p, nondimensional."""
        return 2.0 * math.pi / self.in_plane

    @property
    def multiplier(self) -> float:
        """The linear monodromy multiplier exp( 2 pi lambda / omega_p )."""
        return math.exp(2.0 * math.pi * self.exponent / self.in_plane)


def linear_modes(mu: float, point: int) -> LinearModes:
    """(3) at L1, L2 or L3."""
    if point not in (1, 2, 3):
        raise ValueError(f"L{point}: a collinear point is L1, L2 or L3")
    x = float(libration_points(mu)[point - 1][0])
    c2 = (1.0 - mu) / abs(x + mu) ** 3 + mu / abs(x - 1.0 + mu) ** 3
    root = math.sqrt(9.0 * c2**2 - 8.0 * c2)
    exponent = math.sqrt((c2 - 2.0 + root) / 2.0)
    in_plane = math.sqrt((2.0 - c2 + root) / 2.0)
    return LinearModes(
        point=point,
        x=x,
        c2=c2,
        exponent=exponent,
        in_plane=in_plane,
        vertical=math.sqrt(c2),
        kappa=(in_plane**2 + 1.0 + 2.0 * c2) / (2.0 * in_plane),
    )


@dataclasses.dataclass(frozen=True)
class Guess:
    """A first guess: a state on the turning axes' x-z plane [km, km/s] and its period [s]."""

    state: np.ndarray
    period: float


def lyapunov_guess(system: System, point: int, amplitude: float) -> Guess:
    """(4) at t = 0: the planar linear periodic solution about L1, L2 or L3 of `amplitude` [km] along x, from the x
    axis on the primary's side, and its period."""
    m = linear_modes(system.mu, point)
    a = amplitude / system.length
    state = system.to_km([m.x - a, 0.0, 0.0, 0.0, m.kappa * a * m.in_plane, 0.0])
    return Guess(state=state, period=m.period * system.time)


@dataclasses.dataclass(frozen=True)
class Richardson:
    """Richardson's third-order solution about L1 or L2 (Richardson 1980; spec 0033 (8) to (12)), in the point's
    coordinates: lengths in gamma, the point's distance from the secondary, the time the system's. `amplitude_x` is
    the in-plane amplitude the out-of-plane one asks (11); `state` the solution at tau_1 = 0, on the x-z plane."""

    point: int
    x: float
    gamma: float
    c2: float
    c3: float
    c4: float
    lam: float
    k: float
    a21: float
    a22: float
    a23: float
    a24: float
    a31: float
    a32: float
    b21: float
    b22: float
    b31: float
    b32: float
    d21: float
    d31: float
    d32: float
    s1: float
    s2: float
    l1: float
    l2: float
    delta: float

    def amplitude_x(self, az: float) -> float:
        """(11): A_x of A_z (both in gamma); NaN where no halo has that A_z."""
        ax2 = -(self.delta + self.l2 * az**2) / self.l1
        return math.sqrt(ax2) if ax2 > 0.0 else math.nan

    def frequency(self, ax: float, az: float) -> float:
        """lambda omega, omega = 1 + s1 A_x^2 + s2 A_z^2 (12): tau_1's rate in the system's time."""
        return self.lam * (1.0 + self.s1 * ax**2 + self.s2 * az**2)

    def state(self, ax: float, az: float, dn: float) -> np.ndarray:
        """(10) at tau_1 = 0: x, z and vy (y, vx and vz zero) in gamma and the system's time."""
        x = (self.a21 * ax**2 + self.a22 * az**2 - ax + self.a23 * ax**2 - self.a24 * az**2 + self.a31 * ax**3
             - self.a32 * ax * az**2)
        z = dn * (az - 2.0 * self.d21 * ax * az + self.d32 * az * ax**2 - self.d31 * az**3)
        vy = self.frequency(ax, az) * (self.k * ax + 2.0 * (self.b21 * ax**2 - self.b22 * az**2)
                                       + 3.0 * (self.b31 * ax**3 - self.b32 * ax * az**2))
        return np.array([x, 0.0, z, 0.0, vy, 0.0])


def richardson(mu: float, point: int) -> Richardson:
    """The coefficients of Richardson's solution about L1 or L2 (8), (9)."""
    if point not in (1, 2):
        raise ValueError(f"L{point}: Richardson's halo is about L1 or L2")
    x = float(libration_points(mu)[point - 1][0])
    gamma = abs(x - (1.0 - mu))
    side = 1.0 if point == 1 else -1.0

    def c(n: int) -> float:  # (8)
        return (side**n * mu + (-1.0) ** n * (1.0 - mu) * (gamma / (1.0 - side * gamma)) ** (n + 1)) / gamma**3

    c2, c3, c4 = c(2), c(3), c(4)
    lam = math.sqrt((2.0 - c2 + math.sqrt(9.0 * c2**2 - 8.0 * c2)) / 2.0)
    k = (lam**2 + 1.0 + 2.0 * c2) / (2.0 * lam)
    d1 = 3.0 * lam**2 / k * (k * (6.0 * lam**2 - 1.0) - 2.0 * lam)
    d2 = 8.0 * lam**2 / k * (k * (11.0 * lam**2 - 1.0) - 2.0 * lam)
    a21 = 3.0 * c3 * (k**2 - 2.0) / (4.0 * (1.0 + 2.0 * c2))
    a22 = 3.0 * c3 / (4.0 * (1.0 + 2.0 * c2))
    a23 = -3.0 * c3 * lam / (4.0 * k * d1) * (3.0 * k**3 * lam - 6.0 * k * (k - lam) + 4.0)
    a24 = -3.0 * c3 * lam / (4.0 * k * d1) * (2.0 + 3.0 * k * lam)
    b21 = -3.0 * c3 * lam / (2.0 * d1) * (3.0 * k * lam - 4.0)
    b22 = 3.0 * c3 * lam / d1
    d21 = -c3 / (2.0 * lam**2)
    p = 9.0 * lam**2 + 1.0 - c2
    q = 9.0 * lam**2 + 1.0 + 2.0 * c2
    u1 = 4.0 * c3 * (k * a23 - b21) + k * c4 * (4.0 + k**2)
    u2 = 4.0 * c3 * (k * a24 - b22) + k * c4
    v2 = c3 * (k * b22 + d21 - 2.0 * a24) - c4
    a31 = -9.0 * lam / (4.0 * d2) * u1 + p / (2.0 * d2) * (3.0 * c3 * (2.0 * a23 - k * b21) + c4 * (2.0 + 3.0 * k**2))
    a32 = -(9.0 * lam / 4.0 * u2 + 1.5 * p * v2) / d2
    b31 = 3.0 / (8.0 * d2) * (8.0 * lam * (3.0 * c3 * (k * b21 - 2.0 * a23) - c4 * (2.0 + 3.0 * k**2)) + q * u1)
    b32 = (9.0 * lam * v2 + 3.0 / 8.0 * q * u2) / d2
    d31 = 3.0 / (64.0 * lam**2) * (4.0 * c3 * a24 + c4)
    d32 = 3.0 / (64.0 * lam**2) * (4.0 * c3 * (a23 - d21) + c4 * (4.0 + k**2))
    den = 2.0 * lam * (lam * (1.0 + k**2) - 2.0 * k)
    s1 = (1.5 * c3 * (2.0 * a21 * (k**2 - 2.0) - a23 * (k**2 + 2.0) - 2.0 * k * b21)
          - 3.0 / 8.0 * c4 * (3.0 * k**4 - 8.0 * k**2 + 8.0)) / den
    s2 = (1.5 * c3 * (2.0 * a22 * (k**2 - 2.0) + a24 * (k**2 + 2.0) + 2.0 * k * b22 + 5.0 * d21)
          + 3.0 / 8.0 * c4 * (12.0 - k**2)) / den
    return Richardson(
        point=point, x=x, gamma=gamma, c2=c2, c3=c3, c4=c4, lam=lam, k=k,
        a21=a21, a22=a22, a23=a23, a24=a24, a31=a31, a32=a32, b21=b21, b22=b22, b31=b31, b32=b32,
        d21=d21, d31=d31, d32=d32, s1=s1, s2=s2,
        l1=-1.5 * c3 * (2.0 * a21 + a23 + 5.0 * d21) - 3.0 / 8.0 * c4 * (12.0 - k**2) + 2.0 * lam**2 * s1,
        l2=1.5 * c3 * (a24 - 2.0 * a22) + 9.0 / 8.0 * c4 + 2.0 * lam**2 * s2,
        delta=lam**2 - c2,
    )


def halo_guess(system: System, point: int, amplitude_z: float, branch: str = "southern") -> Guess:
    """Richardson's third-order halo about L1 or L2 (3.4) of out-of-plane amplitude `amplitude_z` [km], at its x-z
    plane crossing on the primary's side (tau_1 = 0), and its period; of the `southern` branch, its crossing farther
    from the x-y plane below it, or the `northern` (`PeriodicOrbit.branch`: about L2 the farther is the other
    crossing). Corrected with z held it converges in a few iterations to A_z of some 50 000 km at the
    Earth and the Moon's L1 and 30 000 km at L2 (spec 0033 increment 33.3); continuation goes further."""
    if branch not in ("southern", "northern"):
        raise ValueError(f"halo_guess: branch '{branch}' is 'southern' or 'northern'")
    r = richardson(system.mu, point)
    az = amplitude_z / system.length / r.gamma
    ax = r.amplitude_x(az)
    if math.isnan(ax):
        raise ValueError(f"halo_guess: no L{point} halo of A_z {amplitude_z} km in Richardson's solution")
    up = r.state(ax, az, 1.0)
    far = -az - 2.0 * r.d21 * ax * az - r.d32 * az * ax**2 + r.d31 * az**3  # (10)'s z at tau_1 = pi, delta = 1
    above = max(up[2], far, key=abs) > 0.0
    s = up if above == (branch == "northern") else r.state(ax, az, -1.0)
    nd = np.array([r.x + r.gamma * s[0], 0.0, r.gamma * s[2], 0.0, r.gamma * s[4], 0.0])
    return Guess(state=system.to_km(nd), period=2.0 * math.pi / r.frequency(ax, az) * system.time)


_SEED = pathlib.Path(__file__).with_name("data") / "jpl_earth_moon.csv"
_SEED_KEYS = ("mass_ratio", "lunit", "tunit", "radius_secondary")
_BRANCHES = {"northern": "N", "southern": "S"}


@dataclasses.dataclass(frozen=True)
class CatalogueFamily:
    """A family of JPL's catalogue as the seed holds it (spec 0033 section 3.5): the API's names (`family`; the
    libration `point`, 0 where it has none; `branch`, "" where it has none), the family's `count` in the catalogue, and
    the seed's members in the catalogue's order (by C): each one's place `index` in it, its nondimensional state
    (`states`, n x 6), `jacobi`, `period` and `stability` index."""

    family: str
    point: int
    branch: str
    count: int
    index: np.ndarray
    states: np.ndarray
    jacobi: np.ndarray
    period: np.ndarray
    stability: np.ndarray

    @property
    def name(self) -> str:
        point = f"L{self.point}" if self.point else None
        return " ".join(part for part in (self.family, point, self.branch) if part)


@dataclasses.dataclass(frozen=True)
class Catalogue:
    """JPL's Three-Body Periodic Orbits of the Earth and the Moon, a seed of each family kept in the wheel (3.5): the
    catalogue's mass ratio `mu`, its units `length` [km] and `time` [s], the Moon's radius it gives, where it comes
    from (`source`), and the families."""

    mu: float
    length: float
    time: float
    radius_secondary: float
    source: str
    families: tuple[CatalogueFamily, ...]

    def family(self, family: str, point: int | None = None, branch: str | None = None) -> CatalogueFamily:
        """The family by the API's names (`branch` "N" or "S" also "northern" or "southern"). Names that fit no family,
        or several, raise ValueError with the families of that name."""
        b = _BRANCHES.get(branch, branch) if branch is not None else None
        fit = [f for f in self.families
               if f.family == family and (point is None or f.point == point) and (b is None or f.branch == b)]
        if len(fit) != 1:
            named = [f.name for f in self.families if f.family == family]
            choices = named or sorted({f.family for f in self.families})
            asked = " ".join(str(v) for v in (family, point, branch) if v is not None)
            raise ValueError(f"catalogue: '{asked}' fits {'several families' if fit else 'no family'} of: "
                             f"{', '.join(choices)}")
        return fit[0]


@functools.cache
def catalogue() -> Catalogue:
    """The seed of JPL's Earth-Moon catalogue (3.5), read once: the package's `data/jpl_earth_moon.csv`, written by
    `tools/gen_orbit_seed.py`."""
    header: dict[str, str] = {}
    counts: dict[tuple[str, int, str], int] = {}
    rows: dict[tuple[str, int, str], list[list[float]]] = {}
    source = ""
    with open(_SEED) as f:
        for line in f:
            if line.startswith("# family: "):
                family, point, branch, count, _ = line[len("# family: "):].split()
                key = (family, int(point), "" if branch == "-" else branch)
                counts[key], rows[key] = int(count), []
            elif line.startswith("# "):
                name, _, value = line[2:].strip().partition(": ")
                if name in _SEED_KEYS:
                    header[name] = value
                elif not source:
                    source = line[2:].strip()
            elif not line.startswith("family,"):
                v = line.rstrip("\n").split(",")
                rows[(v[0], int(v[1]), v[2])].append([float(x) for x in v[3:]])
    families = []
    for key, members in rows.items():
        a = np.array(members)
        families.append(CatalogueFamily(family=key[0], point=key[1], branch=key[2], count=counts[key],
                                        index=a[:, 0].astype(int), states=a[:, 1:7], jacobi=a[:, 7], period=a[:, 8],
                                        stability=a[:, 9]))
    return Catalogue(mu=float(header["mass_ratio"]), length=float(header["lunit"]), time=float(header["tunit"]),
                     radius_secondary=float(header["radius_secondary"]), source=source, families=tuple(families))


def seed(system: System, family: str, point: int | None = None, branch: str | None = None, *,
         jacobi: float | None = None, period: float | None = None) -> Guess:
    """The seed's member of a family of JPL's catalogue (3.5) nearest a Jacobi constant or a period [s] (one of the two;
    the period compared in the system's t*), as a first guess in `system`'s units: the catalogue's nondimensional state
    and period taken as the system's. Where the system's mass ratio differs from the catalogue's the state is not the
    system's orbit: `correct` takes it there."""
    if (jacobi is None) == (period is None):
        raise ValueError("seed: one of jacobi or period chooses the member")
    f = catalogue().family(family, point, branch)
    distance = np.abs(f.jacobi - jacobi) if jacobi is not None else np.abs(f.period - period / system.time)
    k = int(np.argmin(distance))
    return Guess(state=system.to_km(f.states[k]), period=float(f.period[k]) * system.time)


# The share of the guess's period by which an answer may differ and still be the guess's orbit, and by which its next
# crossing may miss half the period (4.1).
_SAME_ORBIT = 0.25
_PERPENDICULAR = 1e-6  # nondimensional: what y, vx and vz of a state perpendicular to the x-z plane may be
_PLANAR = 1e-12  # nondimensional: what z and vz of a planar state may be (the catalogue's are some 1e-20)
_FORMS = ("half", "closed")


@dataclasses.dataclass(frozen=True)
class PeriodicOrbit:
    """A periodic orbit in the turning axes: its `state` at the start [km, km/s], its `period` [s], C, the state half a
    period later (`crossing`: a symmetric orbit's other crossing of the x-z plane) and both places' `distances` from
    the secondary. `form` is the one it was corrected in (4.1), "half" from its perpendicular crossing of the plane or
    "closed" from anywhere, with the `section`, the position component held there; `trajectory` is the half revolution
    or the revolution as solved, `iterations` the correction's, `residual` its worst row, nondimensional. `unknowns`
    are the half form's of x, z and vy that the correction left free, the closed form's components but the section's
    and the "period"; `jacobian` the rows (5) or the closure's partials (15) by them, in km, km/s and s."""

    system: System
    state: np.ndarray
    period: float
    jacobi: float
    crossing: np.ndarray
    distances: tuple[float, float]
    trajectory: Trajectory
    iterations: int
    unknowns: tuple[str, ...]
    form: str = "half"
    section: str = "y"
    residual: float = 0.0
    half_jacobian: np.ndarray | None = dataclasses.field(default=None, repr=False)

    @property
    def state_nd(self) -> np.ndarray:
        return self.system.to_nd(self.state)

    @property
    def period_nd(self) -> float:
        return self.period / self.system.time

    @functools.cached_property
    def jacobian(self) -> np.ndarray:
        if self.half_jacobian is not None:
            return self.half_jacobian
        rows = [i for i, n in enumerate(_COMPONENTS) if not (self.planar and n in ("z", "vz"))]
        columns = [_COMPONENTS.index(n) for n in self.unknowns if n != "period"]
        closure = self._monodromy - np.eye(6)
        return np.column_stack([closure[np.ix_(rows, columns)], _flow(self.system, self.state)[rows]])  # (15)

    @functools.cached_property
    def _monodromy(self) -> np.ndarray:
        return _monodromy(self, 1e-13, 1e-13)

    @functools.cached_property
    def _extremes(self) -> tuple[float, float, float, float]:
        """The least and the greatest distance from the secondary and the least and the greatest z over a revolution
        [km]: at its ends and where the radial velocity and vz are zero along the flight (spec 0037 section 3)."""
        s = self.system
        trajectory = _arc(s, _REVOLUTION, self.state, [], EndCondition(duration=Adjustable(self.period)))
        flight = trajectory.fly(s.universe, rtol=1e-12, atol=1e-12)
        turns = {"distance": f"{s.secondary}.radial_velocity = 0 km/s"}
        if not self.planar:
            turns["height"] = f"{s.center}.vz({s.axes}) = 0 km/s"
        flown = flight.arcs[0]
        epochs = [flown.start.epoch, flown.end.epoch]
        epochs += [c.epoch for c in flight.crossings(turns)]
        functions = {"r": f"{s.secondary}.radius", "z": f"{s.center}.z({s.axes})"}
        values = flight.value(functions, epochs)
        r, z = values["r"], values["z"]
        return float(min(r)), float(max(r)), float(min(z)), float(max(z))

    @property
    def nearest(self) -> float:
        """The least distance from the secondary over the revolution (an NRHO's perilune radius) [km]."""
        return self._extremes[0]

    @property
    def farthest(self) -> float:
        """The greatest (an NRHO's apolune radius) [km]."""
        return self._extremes[1]

    @property
    def planar(self) -> bool:
        return bool(self.state[2] == 0.0 and self.state[5] == 0.0)

    @property
    def branch(self) -> str | None:
        """"northern" where the orbit is farther from the x-y plane above it, "southern" below (the convention of
        Howell and of JPL's catalogue); None for a planar orbit and for one that goes as far on both sides."""
        if self.planar:
            return None
        low, high = self._extremes[2:]
        if abs(low + high) <= 1e-4 * max(high, -low):
            return None
        return "northern" if high > -low else "southern"


def _round(value: float) -> float:
    """A scale or a tolerance to one digit, as a document reads best."""
    return float(f"{value:.0e}")


def _cartesian(system: System, state, free: Sequence[str], scales: dict[str, float]) -> CartesianOrbit:
    values = {}
    for name, value in zip(_COMPONENTS, state):
        value = float(value)
        values[name] = tj.free(value, scale=_round(scales[name])) if name in free else fixed(value)
    return CartesianOrbit(center=system.center, frame=system.axes, **values)


def _scales(system: System) -> dict[str, float]:
    """The unknowns' scales (4.1): l* / 1000 for positions, l* / t* / 100 for velocities, t* / 100 for the period."""
    scales = {n: system.length / 1000.0 if n in "xyz" else system.speed / 100.0 for n in _COMPONENTS}
    return scales | {"period": system.time / 100.0}


def _flow(system: System, state) -> np.ndarray:
    """The state's rate in the turning axes, the equations of motion of (2) [km/s, km/s^2]."""
    mu = system.mu
    x, y, z, vx, vy, vz = system.to_nd(state)
    k1 = (1.0 - mu) / math.sqrt((x + mu) ** 2 + y * y + z * z) ** 3
    k2 = mu / math.sqrt((x - 1.0 + mu) ** 2 + y * y + z * z) ** 3
    rate = [
        2.0 * vy + x - k1 * (x + mu) - k2 * (x - 1.0 + mu),
        -2.0 * vx + y - (k1 + k2) * y,
        -(k1 + k2) * z,
    ]
    return np.concatenate([np.asarray(state[3:], dtype=float), np.array(rate) * system.speed / system.time])


def _arc(system: System, name: str, state, free, end) -> Trajectory:
    """One arc `name` flown forward until `end` from its control point `name`_start (spec 0032 section 12.1)."""
    start = Control(f"{name}_start", system.epoch, 1000.0, _cartesian(system, state, free, _scales(system)))
    arc = Arc(name, system.dynamics, end)
    return Trajectory(name=name, spacecraft=system.spacecraft, timeline=[start, arc])


def _start(arc: str, component: str) -> str:
    """The path of a component of `_arc`'s start, a variable's and a linear term's."""
    return f"timeline.{arc}_start.orbit.{component}"


def _row(name: str, text: str, tolerance: float | None = None) -> pb.Constraint:
    c = pb.Constraint.from_line(name, text)
    if tolerance is not None:
        c.tolerance = _round(tolerance)
    return c


def _component(system: System, name: str, point: str, tolerance: float | None = None, equal: float | None = None):
    unit = "km" if name in "xyz" else "km/s"
    function = f"{system.center}.{name}({system.axes})"
    label = f"{point.replace('.', '_')}_{name}"
    if equal is None:
        big = 100.0 * system.length if unit == "km" else 100.0 * system.speed
        return _row(label, f"{function} in ({-float(big)!r} {unit}, {float(big)!r} {unit}) @ {point}")
    return _row(label, f"{function} = {float(equal)!r} {unit} @ {point}", tolerance)


def _solve(system: System, trajectory: Trajectory, constraints, *, rtol: float, atol: float, max_iterations: int,
           linear=()) -> pb.Solution:
    problem = pb.Problem(name=trajectory.name, constraints=constraints, solver=pb.Solver(max_iterations=max_iterations))
    return pb.solve(system.universe, trajectory, problem, rtol=rtol, atol=atol, linear=list(linear))


def _violations(solution: pb.Solution) -> str:
    worst = max(solution.rows, key=lambda r: abs(r.violation))
    return f"the worst row {worst.name} at {worst.value!r}, {abs(worst.violation):.3g} times its tolerance"


def _perpendicular(system: System, state: np.ndarray) -> bool:
    nd = system.to_nd(state)
    return bool(max(abs(nd[1]), abs(nd[3]), abs(nd[5])) <= _PERPENDICULAR)


def _section_of(state: np.ndarray) -> str:
    """The closed form's section (4.1): y where the orbit crosses its plane fast enough, else the fastest."""
    v = np.abs(state[3:])
    return "y" if v[1] >= 0.3 * np.linalg.norm(v) else "xyz"[int(np.argmax(v))]


def _y_crossing(system: System, state) -> EndCondition:
    direction = "falling" if state[4] > 0.0 else "rising"
    return EndCondition(event=ArcEvent.from_line(f"{system.center}.y({system.axes}) = 0 km {direction}"))


def _form_of(system: System, state: np.ndarray, period: float | None) -> str:
    """The form a guess asks for (4.1): the half revolution where it is perpendicular to the x-z plane and crosses it
    again at half its period, else the closed one."""
    if not _perpendicular(system, state):
        if period is None:
            nd = system.to_nd(state)
            raise ValueError(
                f"correct: the guess is not perpendicular to the x-z plane (nondimensional y {nd[1]:.3g}, vx "
                f"{nd[3]:.3g}, vz {nd[5]:.3g}) and has no period: give Guess(state, period)"
            )
        return "closed"
    if period is None:
        return "half"
    start = [state[0], 0.0, state[2], 0.0, state[4], 0.0]
    # One crossing alone by then: a second one near half the period may not be the perpendicular one.
    latest = Adjustable(0.5 * (1.0 + _SAME_ORBIT) * period)
    trajectory = _arc(system, _ARC, start, [], EndCondition(duration=latest))
    flight = trajectory.fly(system.universe, rtol=1e-9, atol=1e-9)
    y = {"y": f"{system.center}.y({system.axes}) = 0 km"}
    first = flight.arcs[0].start.epoch
    times = [c.epoch - first for c in flight.crossings(y)]
    times = [t for t in times if t > 1e-3 * period]
    return "half" if len(times) == 1 and abs(2.0 * times[0] / period - 1.0) <= _SAME_ORBIT else "closed"


def _family_unknowns(form: str, section: str, planar: bool) -> list[str]:
    """The unknowns along a family (4.3), every one free: the half form's x, z and vy, the closed form's components but
    the section's and the period."""
    if form == "half":
        return ["x", "vy"] if planar else ["x", "z", "vy"]
    return [n for n in _COMPONENTS if n != section and not (planar and n in ("z", "vz"))] + ["period"]


@dataclasses.dataclass(frozen=True)
class OrbitDraft(ScenarioDraft):
    """A periodic orbit's correction before its solve (4.5), from `orbit_draft`: the trajectory and the problem as
    documents to review, change and solve."""

    system: System
    form: str
    section: str
    period: float | None  # the guess's [s], None where it had none
    accept: float

    def orbit(self, *, rtol: float = 1e-13, atol: float = 1e-13) -> PeriodicOrbit:
        """The draft solved as it is, its periodic orbit. Raises NotConverged."""
        solution = self.solve(rtol=rtol, atol=atol)
        return periodic_orbit(self.system, solution, period=self.period, accept=self.accept)


@dataclasses.dataclass(frozen=True)
class _Correction:
    """A correction's descriptions (4.1)."""

    form: str
    section: str
    period: float | None
    trajectory: Trajectory
    problem: pb.Problem
    last: str  # the arc whose end closes the revolution, its duration free
    before: float  # the fixed durations before it [s]


def _half_revolution(system: System, state, planar: bool, hold: dict, tolerance: float) -> tuple:
    unknowns = [n for n in _family_unknowns("half", "y", planar) if n != hold["fix"]]
    start = np.array([state[0], 0.0, state[2], 0.0, state[4], 0.0])
    trajectory = _arc(system, _ARC, start, unknowns, _y_crossing(system, start))
    end = f"{_ARC}.end"
    rows = [_component(system, "vx", end, tolerance * system.speed, 0.0)]
    if not planar:
        rows.append(_component(system, "vz", end, tolerance * system.speed, 0.0))
    if hold["jacobi"] is not None:
        at = f"{_ARC}_start"
        rows.append(_row("jacobi", f"jacobi({system.axes}) = {float(hold['jacobi'])!r} @ {at}", tolerance))
    if hold["period"] is not None:
        rows.append(
            _row("period", f"epoch = {0.5 * float(hold['period'])!r} s @ {end} since {_ARC}_start",
                 tolerance * system.time)
        )
    return trajectory, rows, None, _ARC, 0.0


def _closed_revolution(system: System, state, period: float, section: str, planar: bool, hold: dict, patches: int,
                       tolerance: float) -> tuple:
    free = [n for n in _family_unknowns("closed", section, planar) if n not in (hold["fix"], "period")]
    inner = [n for n in _COMPONENTS if not (planar and n in ("z", "vz"))]
    whole = period if hold["period"] is None else float(hold["period"])
    step = round(whole / patches) if whole > 1000.0 * patches else whole / patches  # whole seconds, to read
    before = float(step * (patches - 1))
    scales = _scales(system)
    timeline = []
    for k in range(patches):
        at = state if k == 0 else fly(system, state, k * step * period / whole)
        if planar:
            at = np.where([n in ("z", "vz") for n in _COMPONENTS], 0.0, at)
        orbit = _cartesian(system, at, free if k == 0 else inner, scales)
        timeline.append(Control("start" if k == 0 else f"patch{k}", system.epoch + k * step, 1000.0, orbit))
        rest = whole - before if k == patches - 1 else float(step)
        free_end = k == patches - 1 and hold["period"] is None
        duration = tj.free(rest, scale=_round(scales["period"])) if free_end else Adjustable(rest)
        timeline.append(Arc(f"part{k + 1}", system.dynamics, EndCondition(duration=duration)))
    trajectory = Trajectory(name=_REVOLUTION, spacecraft=system.spacecraft, timeline=timeline)
    last = f"part{patches}"
    rows = []
    for n in inner:  # (14)
        if n != f"v{section}":
            unit, size = ("km", system.length) if n in "xyz" else ("km/s", system.speed)
            line = f"{system.center}.{n}({system.axes}) = 0 {unit} @ {last}.end since start"
            rows.append(_row(f"closes_{n}", line, tolerance * size))
    if hold["jacobi"] is not None:
        rows.append(_row("jacobi", f"jacobi({system.axes}) = {float(hold['jacobi'])!r} @ start", tolerance))
    matching = None
    if patches > 1:
        matching = pb.Matching(elements="cartesian", position=_round(tolerance * system.length),
                               velocity=_round(tolerance * system.speed))
    return trajectory, rows, matching, last, before


def _correction(system: System, guess, *, fix=None, jacobi=None, period=None, form=None, section=None, patches=2,
                tolerance=1e-13, max_iterations=50, family=False) -> _Correction:
    """4.1's problem; with `family` the family's freedom is a linear row's, which the caller adds."""
    state = np.asarray(getattr(guess, "state", guess), dtype=float)
    guessed = getattr(guess, "period", None)
    held = sum(v is not None for v in (fix, jacobi, period))
    if held + (1 if family else 0) != 1:
        raise ValueError("correct: one of fix, jacobi, period or linear holds the family's freedom")
    if form is None:
        form = _form_of(system, state, guessed)
    elif form not in _FORMS:
        raise ValueError(f"correct: form '{form}' is not one of {', '.join(_FORMS)}")
    elif form == "half" and not _perpendicular(system, state):
        raise ValueError("correct: the half revolution starts perpendicular to the x-z plane (y, vx and vz zero)")
    elif form == "closed" and guessed is None:
        raise ValueError("correct: the closed revolution needs the guess's period: give Guess(state, period)")
    if patches < 1:
        raise ValueError("correct: at least one patch")
    planar = bool(max(abs(state[2]) / system.length, abs(state[5]) / system.speed) <= _PLANAR)
    if planar:
        state = np.where([n in ("z", "vz") for n in _COMPONENTS], 0.0, state)
    if form == "half":
        section = "y"
    else:
        section = section if section is not None else _section_of(state)
        i = _COMPONENTS.index(section)
        if abs(state[i]) <= _PLANAR * system.length:
            state = np.where(np.arange(6) == i, 0.0, state)
    unknowns = [n for n in _family_unknowns(form, section, planar) if n != "period"]
    if fix is not None and fix not in unknowns:
        why = f": the closed form holds {section}, its section" if form == "closed" and fix == section else ""
        raise ValueError(f"correct: fix '{fix}' is not one of {', '.join(unknowns)}{why}")
    hold = {"fix": fix, "jacobi": jacobi, "period": period}
    if form == "half":
        trajectory, rows, matching, last, before = _half_revolution(system, state, planar, hold, tolerance)
    else:
        trajectory, rows, matching, last, before = _closed_revolution(
            system, state, float(guessed), section, planar, hold, patches, tolerance
        )
    problem = pb.Problem(name=trajectory.name, constraints=rows, matching=matching,
                         solver=pb.Solver(max_iterations=max_iterations))
    return _Correction(form=form, section=section, period=guessed, trajectory=trajectory, problem=problem, last=last,
                       before=before)


def correct(
    system: System,
    guess,
    *,
    fix: str | None = None,
    jacobi: float | None = None,
    period: float | None = None,
    form: str | None = None,
    section: str | None = None,
    patches: int = 2,
    tolerance: float = 1e-13,
    accept: float = 1e-9,
    rtol: float = 1e-13,
    atol: float = 1e-13,
    max_iterations: int = 50,
    linear: Sequence[pb.LinearRow] = (),
) -> PeriodicOrbit:
    """A guess (a `Guess`, a `PeriodicOrbit`, or a state alone) corrected to a periodic orbit (4.1). One of `fix` (an
    unknown held at the guess's value: "x", "z" or "vy", in the closed form any component but the section's), `jacobi`
    (C held) or `period` (the period held [s]) takes up the family's freedom.

    `form` "half" flies the half revolution from a perpendicular crossing of the x-z plane until the next, its end
    perpendicular too (5); "closed" the whole revolution in `patches` arcs that meet, its end where it started (14),
    the position component `section` held there (by default y where the orbit crosses its plane fast enough). None: the
    half revolution for a perpendicular guess whose next crossing is at half its period (or that has no period), the
    closed one for any other. With `linear` (half form alone: spec 0032's linear rows on the start's `x`, `z`, `vy` at
    `timeline.half_start.orbit.*`) nothing is held. A planar guess (z and vz zero) stays planar.

    `tolerance` is the rows' in nondimensional units; where the arithmetic allows no better, an answer within `accept`
    stands (`PeriodicOrbit.residual`). Raises NotConverged where the rows are not met, and where the solve went to
    another orbit, its period more than a quarter from the guess's."""
    if linear and form == "closed":
        raise ValueError("correct: linear rows are the half form's")
    c = _correction(system, guess, fix=fix, jacobi=jacobi, period=period, form="half" if linear else form,
                    section=section, patches=patches, tolerance=tolerance, max_iterations=max_iterations,
                    family=bool(linear))  # fmt: skip
    return _solved(system, c, linear, accept, rtol, atol)


def _solved(system: System, c: _Correction, linear, accept: float, rtol: float, atol: float) -> PeriodicOrbit:
    try:
        solution = pb.solve(system.universe, c.trajectory, c.problem, rtol=rtol, atol=atol, linear=list(linear))
    except Error as error:
        if "lunopt" not in str(error):
            raise
        raise NotConverged(f"correct: {error}") from error  # a singular step, at a bifurcation
    return periodic_orbit(system, solution, period=c.period, accept=accept)


def orbit_draft(
    system: System,
    guess,
    *,
    fix: str | None = None,
    jacobi: float | None = None,
    period: float | None = None,
    form: str | None = None,
    section: str | None = None,
    patches: int = 2,
    tolerance: float = 1e-13,
    accept: float = 1e-9,
    max_iterations: int = 50,
) -> OrbitDraft:
    """`correct`'s problem before its solve (4.5), with its arguments: the trajectory and the problem to review as
    files (`OrbitDraft.write`), to solve as they are (`OrbitDraft.orbit`) or, changed, from their files
    (`lunorbit.solve`, then `periodic_orbit`)."""
    c = _correction(system, guess, fix=fix, jacobi=jacobi, period=period, form=form, section=section, patches=patches,
                    tolerance=tolerance, max_iterations=max_iterations)  # fmt: skip
    if c.form == "half":
        how = (
            "half a revolution, from a perpendicular crossing of the x-z plane until the next. The problem asks the "
            "velocity along x and z to be zero there too: by the symmetry the orbit then closes."
        )
    else:
        arcs = "one arc" if patches == 1 else f"{patches} arcs, the start of each met by the one before it"
        how = (
            f"a whole revolution in {arcs}. The problem asks it to end where it started. The {c.section} at the start "
            "is held: it only says where along the orbit the revolution starts. "
            f"v{c.section} needs no row, as the Jacobi constant gives it."
        )
    member = (
        f"whose Jacobi constant is {float(jacobi)!r}" if jacobi is not None
        else f"whose period is {float(period) / 86400.0:.6f} days" if period is not None
        else f"with the {fix} written at the start"
    )  # fmt: skip
    note = (
        "A periodic orbit of the circular three-body problem: a first guess by lunorbit.three_body.orbit_draft, to review "
        f"and to solve. It is {how} The solve finds the member of the orbit's family {member}. `| SCALE` marks a free "
        "value."
    )
    head = textwrap.fill(note, 108, initial_indent="# ", subsequent_indent="# ", break_on_hyphens=False) + "\n"
    return OrbitDraft(
        universe=system.universe,
        trajectory_text=head + readable(c.trajectory.write(), guess=True),
        problem_text=readable(c.problem.write()),
        system=system,
        form=c.form,
        section=c.section,
        period=c.period,
        accept=accept,
    )


def _residual(system: System, solution: pb.Solution) -> float:
    """The worst row's distance from its value, nondimensional (4.1): a tolerance in the row's own unit."""
    sizes = {"position": system.length, "velocity": system.speed, "time": system.time}
    worst = 0.0
    for r in solution.rows:
        last = re.split(r"[._]", r.name)[-1]
        kind = "time" if last in ("period", "epoch") else "position" if last in ("x", "y", "z") else (
            "velocity" if last in ("vx", "vy", "vz") else None
        )
        if last not in ("mass", "arclength"):
            worst = max(worst, abs(r.violation) * r.tolerance / sizes.get(kind, 1.0))
    return worst


def periodic_orbit(system: System, solution: pb.Solution, *, period: float | None = None,
                   accept: float = 1e-9) -> PeriodicOrbit:
    """The periodic orbit of a solved correction (4.5): `orbit_draft`'s documents, changed or not, solved by
    lunorbit.solve. Raises NotConverged where its rows are beyond `accept` (nondimensional), and where it is not
    the guess's orbit: with `period` (the guess's [s]) one more than a quarter from it."""
    residual = _residual(system, solution)
    if not solution.met and not residual <= accept:
        raise NotConverged(
            f"correct: stopped ({solution.stop}) after {solution.iterations} iterations, {_violations(solution)}",
            solution,
        )
    trajectory = solution.trajectory
    arcs = [e for e in trajectory.timeline if e.type != "control"]
    form = "half" if arcs[0].end.event is not None else "closed"
    start = trajectory.timeline[0].orbit
    state = np.array([getattr(start, n).value for n in _COMPONENTS])
    planar = bool(state[2] == 0.0 and state[5] == 0.0)
    flight = trajectory.fly(system.universe, rtol=1e-13, atol=1e-13)
    end = flight.arcs[-1].end.epoch
    flown = end - flight.arcs[0].start.epoch
    functions = {n: f"{system.center}.{n}({system.axes})" for n in _COMPONENTS}
    middle = end if form == "half" else flight.arcs[0].start.epoch + 0.5 * flown
    values = flight.value(functions, [middle, end])
    crossing, last = (np.array([values[n][k] for n in _COMPONENTS]) for k in (0, 1))
    free = [v.path for v in solution.variables]
    if form == "half":
        crossing[[1, 3, 5]] = 0.0
        whole = 2.0 * flown
        section = "y"
        paths = {n: _start(_ARC, n) for n in _family_unknowns(form, section, planar)}
        unknowns = [n for n, p in paths.items() if p in free]
        names = [r.name for r in solution.rows]
        rows = [names.index(f"constraints.{_ARC}_end_{n}") for n in (["vx"] if planar else ["vx", "vz"])]
        jacobian = np.asarray(solution.jacobian)[np.ix_(rows, [free.index(paths[n]) for n in unknowns])]
    else:
        whole = flown
        closing = {r.name.rpartition("closes_")[2] for r in solution.rows if "closes_" in r.name}
        section = next((s for s in "xyz" if f"v{s}" not in closing and not (planar and s == "z")), "y")
        unknowns = _family_unknowns(form, section, planar)
        jacobian = None
        i = _COMPONENTS.index(f"v{section}")
        if abs(last[i] - state[i]) > 1e-6 * system.speed:
            raise NotConverged(
                f"correct: no closed orbit from this guess: the revolution starts at v{section} {state[i]:.6g} km/s and "
                f"ends in the same place at {last[i]:.6g} km/s",
                solution,
            )
    if period is not None and abs(whole / period - 1.0) > _SAME_ORBIT:
        raise NotConverged(
            f"correct: the solve went to another orbit, of period {whole / system.time:.6g} t* for the guess's "
            f"{period / system.time:.6g}",
            solution,
        )
    secondary = np.array([(1.0 - system.mu) * system.length, 0.0, 0.0])
    return PeriodicOrbit(
        system=system,
        state=state,
        period=whole,
        jacobi=float(system.jacobi(state)),
        crossing=crossing,
        distances=(float(np.linalg.norm(state[:3] - secondary)), float(np.linalg.norm(crossing[:3] - secondary))),
        trajectory=trajectory,
        iterations=solution.iterations,
        unknowns=tuple(unknowns),
        form=form,
        section=section,
        residual=residual,
        half_jacobian=jacobian,
    )


def fly(system: System, state: Sequence[float], duration: float, *, rtol: float = 1e-13,
        atol: float = 1e-13) -> np.ndarray:
    """A state [km, km/s] flown for `duration` [s] in the system's dynamics, in the turning axes."""
    trajectory = _arc(system, "flight", state, [], EndCondition(duration=Adjustable(float(duration))))
    rows = [_component(system, n, "flight.end") for n in _COMPONENTS]
    solution = _solve(system, trajectory, rows, rtol=rtol, atol=atol, max_iterations=1)
    return np.array([solution.row(f"constraints.flight_end_{n}").value for n in _COMPONENTS])


def monodromy(orbit: PeriodicOrbit, *, rtol: float = 1e-13, atol: float = 1e-13) -> np.ndarray:
    """The monodromy matrix (4.2): the Jacobian of a whole revolution's end components in the turning axes by the
    start's six, from rows the start already meets (spec 0032 section 11.5 (3)); in km and km/s, rows and columns x to
    vz (its eigenvalues are the nondimensional matrix's)."""
    return orbit._monodromy.copy() if (rtol, atol) == (1e-13, 1e-13) else _monodromy(orbit, rtol, atol)


def _monodromy(orbit: PeriodicOrbit, rtol: float, atol: float) -> np.ndarray:
    system = orbit.system
    end_condition = EndCondition(duration=Adjustable(orbit.period))
    trajectory = _arc(system, _REVOLUTION, orbit.state, _COMPONENTS, end_condition)
    end = f"{_REVOLUTION}.end"
    tolerances = [1e-6 * system.length if n in "xyz" else 1e-6 * system.speed for n in _COMPONENTS]
    rows = [_component(system, n, end, t, float(v)) for n, t, v in zip(_COMPONENTS, tolerances, orbit.state)]
    solution = _solve(system, trajectory, rows, rtol=rtol, atol=atol, max_iterations=10)
    columns = [v.path for v in solution.variables]
    order = [columns.index(_start(_REVOLUTION, n)) for n in _COMPONENTS]
    return np.asarray(solution.jacobian)[:, order]


@dataclasses.dataclass(frozen=True)
class Stability:
    """A periodic orbit's multipliers (the monodromy matrix's eigenvalues), the trivial pair's two, the stability
    indices nu_1, nu_2 (6) (the larger first; real where the pair is real or on the unit circle), JPL's stability
    index (the largest |nu|) and Broucke's (alpha, beta) (7)."""

    multipliers: np.ndarray
    trivial: np.ndarray
    indices: tuple[complex | float, complex | float]
    index: float
    broucke: tuple[float, float]

    @property
    def stable(self) -> bool:
        """Linearly stable: both indices real within [-1, 1]."""
        return all(isinstance(n, float) and abs(n) <= 1.0 for n in self.indices)


def _index(pair: complex) -> complex | float:
    nu = (pair + 1.0 / pair) / 2.0
    return float(nu.real) if abs(nu.imag) <= 1e-9 * max(1.0, abs(nu)) else complex(nu)


def stability(orbit_or_matrix) -> Stability:
    """(6) and (7) of an orbit's monodromy matrix (or of the matrix itself)."""
    m = monodromy(orbit_or_matrix) if isinstance(orbit_or_matrix, PeriodicOrbit) else np.asarray(orbit_or_matrix)
    eigenvalues = np.linalg.eigvals(m)
    rest = sorted(eigenvalues, key=lambda w: abs(w - 1.0))
    trivial, rest = np.array(rest[:2]), list(rest[2:])
    rest.sort(key=abs, reverse=True)
    first = rest.pop(0)
    partner = min(range(len(rest)), key=lambda k: abs(rest[k] - 1.0 / first))
    rest.pop(partner)
    indices = sorted([_index(complex(first)), _index(complex(rest[0]))], key=abs, reverse=True)
    trace = float(np.trace(m))
    alpha = 2.0 - trace
    beta = (alpha**2 + 2.0 - float(np.trace(m @ m))) / 2.0
    return Stability(
        multipliers=eigenvalues,
        trivial=trivial,
        indices=(indices[0], indices[1]),
        index=float(abs(indices[0])),
        broucke=(alpha, beta),
    )


_stability_of = stability  # continue_family's keyword hides the function


def _all_free(orbit: PeriodicOrbit) -> PeriodicOrbit:
    """The orbit with every unknown of its form free (the half's with a linear row holding x), so that its Jacobian has
    every column."""
    if orbit.form == "closed" or len(orbit.unknowns) == len(_family_unknowns("half", "y", orbit.planar)):
        return orbit
    scale = _scales(orbit.system)["x"]
    hold = pb.LinearRow("hold", [pb.LinearTerm(_start(_ARC, "x"), 1.0 / scale, float(orbit.state[0]))], 0.0)
    return correct(orbit.system, orbit, linear=[hold])


def _jacobi_gradient(orbit: PeriodicOrbit) -> np.ndarray:
    """C's partials (2) by the family's unknowns in their scales (the period's zero): 2 dOmega/dr, the turning axes'
    rate of v without its Coriolis part, and -2 v."""
    s = orbit.system
    flow = s.to_nd(np.concatenate([np.zeros(3), _flow(s, orbit.state)[3:] * s.time]))[3:]
    _, _, _, vx, vy, vz = orbit.state_nd
    by = dict(zip(_COMPONENTS, (
        2.0 * (flow[0] - 2.0 * vy), 2.0 * (flow[1] + 2.0 * vx), 2.0 * flow[2], -2.0 * vx, -2.0 * vy, -2.0 * vz,
    )))  # fmt: skip
    scales = _scales(s)
    names = _family_unknowns(orbit.form, orbit.section, orbit.planar)
    return np.array(
        [0.0 if n == "period" else by[n] * scales[n] / (s.length if n in "xyz" else s.speed) for n in names]
    )


def tangent(orbit: PeriodicOrbit, previous: np.ndarray | None = None, jacobi_direction: float = -1.0) -> np.ndarray:
    """The family's tangent at an orbit (4.3), of unit length in the unknowns' scales: the half form's the null vector
    of the rows' Jacobian (5) by x, z, vy (planar x, vy), the closed form's that of (15) by its components and the
    period; its sign that of `previous` (t . t_previous > 0), else the one along which C changes with the sign of
    `jacobi_direction`."""
    orbit = _all_free(orbit)
    scales = _scales(orbit.system)
    matrix = orbit.jacobian * np.array([scales[n] for n in orbit.unknowns])
    if orbit.form == "closed":
        sizes = [orbit.system.length] * 3 + [orbit.system.speed] * 3
        matrix = matrix / np.array([s for n, s in zip(_COMPONENTS, sizes) if not (orbit.planar and n in ("z", "vz"))])[
            :, None
        ]
    t = np.linalg.svd(matrix)[2][-1]
    reference = previous if previous is not None else jacobi_direction * _jacobi_gradient(orbit)
    return -t if t @ reference < 0.0 else t


def _arclength_step(orbit: PeriodicOrbit, t: np.ndarray, ds: float, solve: dict) -> PeriodicOrbit:
    """The member ds along t from orbit (in the unknowns' scales): the predictor its guess, t . ( u - u0 ) = ds a
    linear row (spec 0032 section 11.5 (2)); the period's term on the last arc's duration, the others' fixed. Raises
    NotConverged too where the member found is more than half a step from the predictor."""
    system = orbit.system
    scales = _scales(system)
    moves = {n: ds * c * scales[n] for n, c in zip(_family_unknowns(orbit.form, orbit.section, orbit.planar), t)}
    state = orbit.state + np.array([moves.get(n, 0.0) for n in _COMPONENTS])
    guess = Guess(state=state, period=orbit.period + moves.get("period", 0.0))
    settings = dict(solve)
    accept, rtol, atol = settings.pop("accept", 1e-9), settings.pop("rtol", 1e-13), settings.pop("atol", 1e-13)
    c = _correction(system, guess, form=orbit.form, section=orbit.section, family=True, **settings)
    prefix = f"timeline.{_ARC}_start" if orbit.form == "half" else "timeline.start"
    terms = []
    for name, component in zip(moves, t):
        if name == "period":
            terms.append(pb.LinearTerm(f"timeline.{c.last}.end", component / scales[name], orbit.period - c.before))
        else:
            at = float(orbit.state[_COMPONENTS.index(name)])
            terms.append(pb.LinearTerm(f"{prefix}.orbit.{name}", component / scales[name], at))
    row = pb.LinearRow("arclength", terms, ds)
    found = _solved(system, c, [row], accept, rtol, atol)
    values = dict(zip(_COMPONENTS, found.state)) | {"period": found.period}
    aimed = dict(zip(_COMPONENTS, state)) | {"period": guess.period}
    off = math.sqrt(sum(((values[n] - aimed[n]) / scales[n]) ** 2 for n in moves))
    if off > 0.5 * abs(ds):
        raise NotConverged(
            f"correct: an orbit {off / abs(ds):.2g} steps from the one predicted along the family, another family's or "
            f"past a sharp turn"
        )
    return found


_PARAMETERS = (*_COMPONENTS, "jacobi", "period")


def _parameter(orbit: PeriodicOrbit, name: str) -> float:
    if name in ("jacobi", "period"):
        return float(getattr(orbit, name))
    return float(orbit.state[_COMPONENTS.index(name)])


def _natural_step(members: list[PeriodicOrbit], name: str, ds: float, solve: dict) -> PeriodicOrbit:
    """The member whose parameter is the last's plus ds, from the secant through the last two (or the last)."""
    last = members[-1]
    state, period = last.state.copy(), last.period
    if len(members) > 1:
        before = members[-2]
        change = _parameter(last, name) - _parameter(before, name)
        if change != 0.0:
            state += (last.state - before.state) * ds / change
            period += (last.period - before.period) * ds / change
    value = _parameter(last, name) + ds
    settings = {"form": last.form, "section": last.section, **solve}
    if name in ("jacobi", "period"):
        return correct(last.system, Guess(state, period), **{name: value}, **settings)
    state[_COMPONENTS.index(name)] = value
    return correct(last.system, Guess(state, period), fix=name, **settings)


@dataclasses.dataclass(frozen=True)
class Event:
    """Where a family changes, between members `after` and `after + 1` (4.3): `kind` "bifurcation" (a stability index
    crossed 1: another family branches there, the halo's from the Lyapunov's), "period doubling" (one crossed -1) or
    "fold" (C turned: a fold of the natural parameter C); `index` the crossing index's place in `Stability.indices`;
    `orbit` the orbit there, located to 1e-6 of the step."""

    kind: str
    after: int
    orbit: PeriodicOrbit
    index: int | None = None


@dataclasses.dataclass
class Family:
    """A family of periodic orbits (4.3, 4.4): its members in order, their stability where asked, the events between
    them and why the continuation stopped."""

    system: System
    members: list[PeriodicOrbit]
    stabilities: list[Stability | None]
    events: list[Event]
    stop: str

    def values(self, name: str) -> np.ndarray:
        """A value of every member: a component "x" to "vz", "jacobi", "period", "nearest" or "farthest"."""
        if name in ("nearest", "farthest"):
            return np.array([getattr(m, name) for m in self.members])
        return np.array([_parameter(m, name) for m in self.members])


def _crossings(a: Stability | None, b: Stability | None) -> list[tuple[str, int, float]]:
    """The indices that crossed +1 or -1 between two members: (kind, place, the level)."""
    if a is None or b is None:
        return []
    found = []
    for k, (u, v) in enumerate(zip(a.indices, b.indices)):
        if isinstance(u, float) and isinstance(v, float):
            for level, kind in ((1.0, "bifurcation"), (-1.0, "period doubling")):
                if (u - level) * (v - level) < 0.0:
                    found.append((kind, k, level))
    return found


def _bisect(member_at, g, ds: float) -> PeriodicOrbit:
    """The member where g changes sign between 0 and ds along the step, by bisection to 1e-6 of ds; where no member
    converges at a place (the closed form's problem is singular at a bifurcation), another beside it, and where none
    does there, the last found."""
    lo, hi = 0.0, ds
    g_lo = g(member_at(0.0))
    orbit = None
    while abs(hi - lo) > 1e-6 * abs(ds):
        found = None
        for share in (0.5, 0.4, 0.6):
            mid = lo + share * (hi - lo)
            try:
                found = member_at(mid)
                break
            except NotConverged:
                continue
        if found is None:
            break
        orbit = found
        g_mid = g(orbit)
        if g_mid * g_lo > 0.0:
            lo, g_lo = mid, g_mid
        else:
            hi = mid
    return orbit if orbit is not None else member_at(hi)


def _outside(orbit: PeriodicOrbit, bounds: dict) -> str | None:
    for name, (low, high) in bounds.items():
        value = getattr(orbit, name) if name in ("nearest", "farthest") else _parameter(orbit, name)
        if (low is not None and value < low) or (high is not None and value > high):
            return f"{name} {value!r} outside ({low}, {high})"
    return None


def continue_family(
    orbit: PeriodicOrbit,
    steps: int,
    *,
    step: float = 0.5,
    parameter: str | None = None,
    jacobi_direction: float = -1.0,
    bounds: dict | None = None,
    stability: bool = False,
    max_step: float | None = None,
    **solve,
) -> Family:
    """Continuation along the orbit's family (4.3), at most `steps` members after it. Pseudo-arclength by default
    (`step` in the unknowns' scales, l* / 1000 and l* / t* / 100; the first step's direction that in which C changes
    with the sign of `jacobi_direction`); with `parameter` (an unknown of the orbit's form, "x", "z", "vy" [km,
    km/s] or the closed form's, "jacobi" or "period" [s]) the natural parameter stepped by `step` in its unit. Every
    member is corrected in the orbit's form, its section held where the orbit's is. The step grows by half after a
    member in at most three iterations (to `max_step`, 20 times the first by default) and halves after a failure, to a
    tenth of the first; a member more than half a step from where the tangent expects it is another family's and counts
    as a failure. `bounds` (name to (min, max), None open; names as `Family.values`) stop it at the first member
    outside. With `stability` every member's (6) and (7), and the bifurcations and period doublings located;
    pseudo-arclength locates C's folds. Further keywords go to `correct`."""
    if parameter is not None and parameter not in _PARAMETERS:
        raise ValueError(f"continue_family: parameter '{parameter}' is not one of {', '.join(_PARAMETERS)}")
    bounds = dict(bounds or {})
    max_step = max_step if max_step is not None else 20.0 * abs(step)
    members = [_all_free(orbit) if parameter is None else orbit]
    stabilities = [_stability_of(orbit) if stability else None]
    t = tangent(members[0], jacobi_direction=jacobi_direction) if parameter is None else None
    events: list[Event] = []
    ds = step
    reason = f"{steps} members"
    while len(members) <= steps:
        last = members[-1]
        try:
            new = _natural_step(members, parameter, ds, solve) if t is None else _arclength_step(last, t, ds, solve)
        except NotConverged as error:
            ds /= 2.0
            if abs(ds) < abs(step) / 10.0:
                reason = f"no member at a tenth of the first step after member {len(members) - 1}: {error}"
                break
            continue
        new_t = tangent(new, previous=t) if t is not None else None
        new_stability = _stability_of(new) if stability else None
        events += _events(members, t, ds, new, new_t, stabilities[-1], new_stability, parameter, solve)
        members.append(new)
        stabilities.append(new_stability)
        t = new_t
        out = _outside(new, bounds)
        if out is not None:
            reason = out
            break
        if new.iterations <= 3:
            ds = math.copysign(min(abs(ds) * 1.5, max_step), ds)
    return Family(system=orbit.system, members=members, stabilities=stabilities, events=events, stop=reason)


def _events(members, t, ds, new, new_t, before, after, parameter, solve) -> list[Event]:
    last = members[-1]
    index = len(members) - 1
    if t is None:
        def member_at(f):
            return last if f == 0.0 else _natural_step(members, parameter, f, solve)
    else:
        def member_at(f):
            return last if f == 0.0 else _arclength_step(last, t, f, solve)
    found = []
    for kind, k, level in _crossings(before, after):
        def crossing(o, k=k, level=level):
            nu = _stability_of(o).indices[k]
            return (nu.real if isinstance(nu, complex) else nu) - level
        found.append(Event(kind=kind, after=index, orbit=_bisect(member_at, crossing, ds), index=k))
    if t is not None and (_jacobi_gradient(last) @ t) * (_jacobi_gradient(new) @ new_t) < 0.0:
        def turn(o):
            return _jacobi_gradient(o) @ tangent(o, previous=t)
        found.append(Event(kind="fold", after=index, orbit=_bisect(member_at, turn, ds)))
    return found


def out_of_plane(orbit: PeriodicOrbit, amplitude: float, branch: str = "southern", **solve) -> PeriodicOrbit:
    """The orbit of the family that branches from a planar orbit where an index crosses 1 (the halo's from the
    Lyapunov's) with |z| [km] held at `amplitude` at its start, of the `branch` ("southern" or "northern")."""
    if branch not in ("southern", "northern"):
        raise ValueError(f"out_of_plane: branch '{branch}' is 'southern' or 'northern'")
    state = orbit.state.copy()
    state[2] = -abs(amplitude)
    found = correct(orbit.system, Guess(state, orbit.period), fix="z", form="half", **solve)
    if found.branch != branch:
        state[2] = abs(amplitude)
        found = correct(orbit.system, Guess(state, orbit.period), fix="z", form="half", **solve)
    return found


_COLUMNS = ("x_km", "y_km", "z_km", "vx_km_s", "vy_km_s", "vz_km_s", "period_s", "jacobi", "nu1", "nu2", "nearest_km",
            "farthest_km", "x", "y", "z", "vx", "vy", "vz", "period")


def write_family(family: Family, path) -> None:
    """The family as CSV (4.4): a header of the system's values (lines of "# key: value"), then a row a member, its
    values written to read back to the same bits; a stability index is NaN where it was not asked or is complex."""
    s = family.system
    header = {
        "kind": "lunorbit.three_body family",
        "dynamics": s.dynamics,
        "center": s.center,
        "axes": s.axes,
        "primary": s.primary,
        "secondary": s.secondary,
        "mu": repr(s.mu),
        "length_km": repr(s.length),
        "time_s": repr(s.time),
        "stop": family.stop.replace("\n", " "),
    }
    lines = [f"# {k}: {v}" for k, v in header.items()]
    lines.append(",".join(_COLUMNS))
    for orbit, st in zip(family.members, family.stabilities):
        nu = [n if isinstance(n, float) else math.nan for n in (st.indices if st is not None else (math.nan,) * 2)]
        values = [*orbit.state, orbit.period, orbit.jacobi, *nu, orbit.nearest, orbit.farthest, *orbit.state_nd,
                  orbit.period_nd]
        lines.append(",".join(repr(float(v)) for v in values))
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


@dataclasses.dataclass(frozen=True)
class FamilyTable:
    """A family file read (4.4): its header by key and its columns by name."""

    header: dict[str, str]
    columns: dict[str, np.ndarray]


def read_family(path) -> FamilyTable:
    """A family file written by `write_family`."""
    header: dict[str, str] = {}
    rows: list[list[float]] = []
    names: list[str] = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("# "):
                key, _, value = line[2:].partition(": ")
                header[key] = value
            elif not names:
                names = line.split(",")
            elif line:
                rows.append([float(v) for v in line.split(",")])
    data = np.array(rows, dtype=float).reshape(len(rows), len(names))
    return FamilyTable(header=header, columns={n: data[:, i] for i, n in enumerate(names)})


# Y4, the transition to the ephemeris model (spec 0034 section 3).


@dataclasses.dataclass(frozen=True)
class Apsis:
    """A perilune or an apolune of a flight in the ephemerides: its epoch, its distance from the secondary [km] and the
    state about the secondary in ICRF [km, km/s]."""

    epoch: Epoch
    radius: float
    state: np.ndarray


@dataclasses.dataclass(frozen=True)
class EphemerisOrbit:
    """An orbit's revolutions solved in a universe's ephemerides (spec 0034 section 3.3): the `solution` (its
    trajectory, one arc a patch, `p0` to `p{N-1}`), each patch's `epochs` and `states` (in the turning axes about the
    barycentre, the velocity relative to them [km, km/s]) as solved, the `guess`es (3) placed, the meetings' `gaps` in
    position [km] and velocity [km/s] (one row a meeting), and the flight's `perilunes` and `apolunes` (each patch's
    next ones, once, within the trajectory's span). `phases` are the patches' places on the `orbit` of the circular
    problem it was made from, in revolutions from its crossing."""

    orbit: PeriodicOrbit
    phases: np.ndarray
    solution: pb.Solution
    epochs: list[Epoch]
    states: np.ndarray
    guess: np.ndarray
    gaps: np.ndarray
    perilunes: list[Apsis]
    apolunes: list[Apsis]

    @property
    def trajectory(self) -> Trajectory:
        return self.solution.trajectory


def _barycentre(universe: Universe, primary: str, secondary: str) -> str:
    """The body of the universe whose NAIF id is the pair's barycentre's (the Earth and the Moon's: 3)."""
    ids = {b.name: b.naif_id for b in universe.bodies}
    second = ids.get(secondary)
    if second is None or second < 100:
        raise ValueError(f"to_ephemeris: {secondary} is no planet's moon: name the barycentre as `center`")
    found = [b.name for b in universe.bodies if b.naif_id == second // 100]
    if not found:
        raise ValueError(
            f"to_ephemeris: the universe has no body of NAIF id {second // 100}, the barycentre of {primary} and "
            f"{secondary}: add it (naif_id: {second // 100}) or name it as `center`"
        )
    return found[0]


def _apsides(universe: Universe, dynamics: str, spacecraft: str, secondary: str, starts, end: Epoch,
             rtol: float, atol: float) -> tuple[list[Apsis], list[Apsis]]:
    """Each start's (a control point's) next perilune and apolune (the secondary's radial velocity through zero, rising
    and falling), once, before `end`: one flight of an arc a start and a direction (the files read once, the arcs on
    threads)."""
    center = _named(universe.dynamics, dynamics, "dynamics").center
    directions = ("rising", "falling")
    timeline = []
    for d in directions:
        for k, start in enumerate(starts):
            event = ArcEvent.from_line(f"{secondary}.radial_velocity = 0 km/s {d}")
            timeline += [Control(f"{d}{k}_start", start.epoch, start.mass, start.orbit),
                         Arc(f"{d}{k}", dynamics, EndCondition(event=event))]
    apsides = Trajectory(name="apsides", spacecraft=spacecraft, timeline=timeline)
    flown = apsides.fly(universe, rtol=rtol, atol=atol, dense=False).arcs
    # Each arc's kind by its place (the starts' perilunes first); none at the start itself or beyond the trajectory.
    ends = [(k // len(starts), f) for k, f in enumerate(flown)
            if f.end.epoch - f.start.epoch >= 1.0 and end - f.end.epoch >= 0.0]
    shift = np.zeros((len(ends), 6))
    if center != secondary and ends:
        shift = np.atleast_2d(universe.state(secondary, [f.end.epoch for _, f in ends], center=center))
    found: tuple[list[Apsis], list[Apsis]] = ([], [])
    for (kind, f), x0 in zip(ends, shift):
        if any(abs(f.end.epoch - a.epoch) < 1.0 for a in found[kind]):
            continue
        x = np.asarray(f.end.x) - x0
        found[kind].append(Apsis(epoch=f.end.epoch, radius=float(np.linalg.norm(x[:3])), state=x))
    return tuple(sorted(apsides, key=lambda a: a.epoch - end) for apsides in found)


@dataclasses.dataclass(frozen=True)
class EphemerisDraft(ScenarioDraft):
    """An orbit's revolutions placed in an ephemeris model, before the solve that joins them (`ephemeris_draft`)."""

    guess: np.ndarray  # the placed states, a row a patch [km, km/s]
    phases: np.ndarray  # the patches' places on the orbit, in revolutions from its crossing


def _turning_axes(universe: Universe, primary: str, secondary: str, who: str) -> str:
    """The universe's axes that turn with the two bodies, of date."""
    pair = ("rotating", primary, secondary)
    axes = [a.name for a in universe.axes if (a.type, a.body, a.secondary) == pair and a.epoch is None]
    if not axes:
        raise ValueError(
            f"{who}: the universe has no axes turning with {primary} and {secondary} of date: "
            f"add axes of type rotating with body {primary} and secondary {secondary}"
        )
    return axes[0]


def _placed(relative: np.ndarray, rho: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Spec 0034 (3): a nondimensional state of the circular problem where the secondary's state about the primary is
    `relative`, in the turning axes of date about the barycentre [km, km/s]; the bodies' distance [km] and the turn's
    rate [rad/s] there."""
    r, v = relative[:3], relative[3:]
    length = float(np.linalg.norm(r))
    rate = float(np.dot(r, v)) / length
    turn = float(np.linalg.norm(np.cross(r, v))) / length**2
    return np.concatenate([length * rho[:3], rate * rho[:3] + length * turn * rho[3:]]), length, turn


def ephemeris_draft(
    orbit: PeriodicOrbit,
    universe: Universe,
    dynamics: str,
    epoch: Epoch,
    revolutions: int,
    *,
    patches: int = 4,
    phase: float | None = None,
    free_epochs: bool = False,
    center: str | None = None,
    spacecraft: str | None = None,
    position: float = 1e-6,
    velocity: float = 1e-9,
    max_iterations: int = 100,
) -> EphemerisDraft:
    """The orbit's revolutions in `universe`'s ephemerides (spec 0034 section 3.3), from its crossing (its `state`) at
    `epoch`: `patches` places a revolution, evenly spaced in the orbit's time, the first `phase` of a revolution after
    the crossing (by default half a patch's spacing: no patch at a crossing, at whose perilune the flight is the most
    sensitive), over `revolutions`; each placed by (3) at the epoch t = epoch + ( tau - tau0 ) t* in the universe's axes
    that turn with the orbit's two bodies (of date, about their barycentre: `center`, or the body of the barycentre's
    NAIF id), from the bodies' distance l, its rate and the turn's rate n there (`Universe.state`); the start
    of an arc of `dynamics` for its patch's time, its six components free (scales l / 1000 and l n / 100); each arc
    meets the next within `position` [km] and `velocity` [km/s]. With `free_epochs` the inner arcs' epochs and every
    duration but the last are free too. No objective: a solve is for a feasible trajectory, the least change from the
    placed states. A draft (`lunorbit.problem.ScenarioDraft`): its documents to write, review and solve; `to_ephemeris` solves it at
    once."""
    system = orbit.system
    if revolutions < 1 or patches < 1:
        raise ValueError("to_ephemeris: at least one revolution and one patch")
    if any(b.naif_id is None for b in universe.bodies):
        universe = universe.resolved()
    craft = _craft(universe, spacecraft)
    axes = _turning_axes(universe, system.primary, system.secondary, "to_ephemeris")
    bary = center if center is not None else _barycentre(universe, system.primary, system.secondary)
    n_arcs = revolutions * patches
    step = orbit.period / patches
    first = 0.5 / patches if phase is None else phase
    # The orbit's states at the patches' places in its revolution, nondimensional (rho, rho').
    places = []
    for k in range(patches):
        shift = ((first + k / patches) % 1.0) * orbit.period
        state = orbit.state if shift == 0.0 else fly(system, orbit.state, shift)
        places.append(system.to_nd(state))
    epochs = [epoch + first * orbit.period + k * step for k in range(n_arcs)]
    moon = np.atleast_2d(universe.state(system.secondary, epochs, center=system.primary))
    guess = np.zeros((n_arcs, 6))
    timeline = []
    for k in range(n_arcs):
        guess[k], length, turn = _placed(moon[k], places[k % patches])
        scales = {n: length / 1000.0 if n in "xyz" else length * turn / 100.0 for n in _COMPONENTS}
        orbit_k = CartesianOrbit(
            center=bary, frame=axes,
            **{n: tj.free(float(guess[k, i]), scale=scales[n]) for i, n in enumerate(_COMPONENTS)})
        inner = free_epochs and k > 0
        start = Control(f"p{k}_start",
                           AdjustableEpoch(epochs[k], free=inner, scale=system.time / 100.0 if inner else None),
                           1000.0, orbit_k)
        last = k == n_arcs - 1
        duration = tj.free(step, scale=system.time / 100.0) if free_epochs and not last else Adjustable(step)
        timeline += [start, Arc(f"p{k}", dynamics, EndCondition(duration=duration))]
    trajectory = Trajectory(name="ephemeris", spacecraft=craft, timeline=timeline)
    problem = pb.Problem(
        name="ephemeris",
        matching=pb.Matching(elements="cartesian", position=position, velocity=velocity) if n_arcs > 1 else None,
        solver=pb.Solver(max_iterations=max_iterations),
    )
    note = (
        f"A first guess by lunorbit.three_body.ephemeris_draft, to review and to solve: {revolutions} revolutions of a\n"
        f"periodic orbit of the circular three-body problem in {patches} patches each, placed in the ephemerides at\n"
        f"their epochs. Each patch is a control point and an arc, which the solve makes meet the next."
    )
    phases = first + np.arange(n_arcs) / patches
    return EphemerisDraft.of(universe, trajectory, problem, note, guess=guess, phases=phases)


def to_ephemeris(
    orbit: PeriodicOrbit,
    universe: Universe,
    dynamics: str,
    epoch: Epoch,
    revolutions: int,
    *,
    patches: int = 4,
    phase: float | None = None,
    free_epochs: bool = False,
    center: str | None = None,
    spacecraft: str | None = None,
    position: float = 1e-6,
    velocity: float = 1e-9,
    rtol: float = 1e-12,
    atol: float = 1e-12,
    max_iterations: int = 100,
) -> EphemerisOrbit:
    """`ephemeris_draft`'s guess solved as it is: the orbit's revolutions in `universe`'s ephemerides as one trajectory,
    with its perilunes and apolunes. Raises NotConverged."""
    draft = ephemeris_draft(
        orbit, universe, dynamics, epoch, revolutions, patches=patches, phase=phase, free_epochs=free_epochs,
        center=center, spacecraft=spacecraft, position=position, velocity=velocity, max_iterations=max_iterations,
    )  # fmt: skip
    return ephemeris_orbit(orbit, draft.solve(rtol=rtol, atol=atol), draft.phases, guess=draft.guess, rtol=rtol,
                           atol=atol)


def ephemeris_orbit(orbit: PeriodicOrbit, solution: pb.Solution, phases, *, guess: np.ndarray | None = None,
                    rtol: float = 1e-12, atol: float = 1e-12) -> EphemerisOrbit:
    """The orbit of a solved `ephemeris_draft`, solved here or from its files, changed or not: `phases` are its
    patches' places on the `orbit` (the draft's `phases`), `guess` the states they started from (none: as solved).
    Raises NotConverged where a row is not met."""
    universe, craft = solution.universe, solution.trajectory.spacecraft
    if not solution.met:
        message = f"to_ephemeris: stopped ({solution.stop}) after {solution.iterations} iterations"
        if solution.rows:
            message += ", " + _violations(solution)
        raise NotConverged(message, solution)
    solved = solution.trajectory
    starts = [e for e in solved.timeline if e.type == "control"]
    states = np.array([[getattr(s.orbit, n).value for n in _COMPONENTS] for s in starts])
    phases = np.asarray(phases, dtype=float)
    if len(phases) != len(starts):
        raise ValueError(f"ephemeris_orbit: {len(phases)} phases for {len(starts)} patches")
    dynamics = next(e.dynamics for e in solved.timeline if e.type == "flight")
    flight = solved.fly(universe, rtol=rtol, atol=atol, dense=False)
    gaps = np.array([[np.linalg.norm(m.position), np.linalg.norm(m.velocity)] for m in flight.meetings]).reshape(-1, 2)
    end = flight.arcs[-1].end.epoch
    perilunes, apolunes = _apsides(universe, dynamics, craft, orbit.system.secondary, starts, end, rtol, atol)
    return EphemerisOrbit(
        orbit=orbit,
        phases=phases,
        solution=solution,
        epochs=[s.epoch.value for s in starts],
        states=states,
        guess=states if guess is None else guess,
        gaps=gaps,
        perilunes=perilunes,
        apolunes=apolunes,
    )


# ---------------------------------------------------------------------------------------------------------------------
# The two-impulse transfer (spec 0036 section 6).


@dataclasses.dataclass(frozen=True)
class Transfer:
    """A two-impulse transfer solved (spec 0036 section 6): the departure's place on its circle (its true longitude
    about the primary in the bodies' plane, the secondary on +x at the epoch) [rad], each burn's delta v [km/s] and
    in-plane angle in the TNW axes about the barycentre of the state before it [rad], the time of flight to the
    perilune [s], the delta v's sum [km/s], the arrival's sense, the trajectory at the answer and the solve."""

    departure_place: float
    departure_delta_v: float
    departure_angle: float
    time_of_flight: float
    arrival_delta_v: float
    arrival_angle: float
    delta_v: float
    prograde: bool
    trajectory: Trajectory
    solution: pb.Solution


def _tnw_angle(r: np.ndarray, v: np.ndarray, d: np.ndarray) -> float:
    """The in-plane angle of the direction d in the TNW axes of the state ( r, v ), spec 0032's spherical law."""
    h = np.cross(r, v)
    momentum = h / np.linalg.norm(h)
    along = v / np.linalg.norm(v)
    outward = np.cross(along, momentum)
    return math.atan2(float(d @ outward), float(d @ along))


def _circle_state(system: System, body: str, t: float) -> tuple[np.ndarray, np.ndarray]:
    """A body's state about the barycentre on its circle t [s] after the bodies' epoch, the secondary on +x then."""
    n = 1.0 / system.time
    radius = (1.0 - system.mu) * system.length if body == system.secondary else -system.mu * system.length
    c, s = math.cos(n * t), math.sin(n * t)
    return np.array([radius * c, radius * s, 0.0]), np.array([-radius * n * s, radius * n * c, 0.0])


def _burn_angles(system: System, guess: conics.PatchedConic, r0: float, rf: float, mu1: float, mu2: float):
    """The patched conic's burns as in-plane angles in the barycentric TNW axes of the states before them: tangential
    about the primary at the departure, against the motion about the secondary at its periapsis."""
    theta = guess.departure_angle
    radial = np.array([math.cos(theta), math.sin(theta), 0.0])
    along = np.array([-math.sin(theta), math.cos(theta), 0.0])
    r, v = _circle_state(system, system.primary, 0.0)
    departure = _tnw_angle(r + r0 * radial, v + math.sqrt(mu1 / r0) * along, along)
    phi = guess.periapsis_angle
    radial = np.array([math.cos(phi), math.sin(phi), 0.0])
    along = (1.0 if guess.prograde else -1.0) * np.array([-math.sin(phi), math.cos(phi), 0.0])
    r, v = _circle_state(system, system.secondary, guess.time_of_flight)
    speed = math.sqrt(guess.v_infinity**2 + 2.0 * mu2 / rf)
    arrival = _tnw_angle(r + rf * radial, v + speed * along, -along)
    return departure, arrival


def transfer_draft(
    system: System,
    departure_radius: float,
    arrival_radius: float,
    guess: conics.PatchedConic | None = None,
    *,
    time_of_flight: float | None = None,
    prograde: bool = True,
    tolerance: float = 1e-6,
    speed_tolerance: float = 1e-9,
    max_iterations: int = 100,
) -> ScenarioDraft:
    """The first guess of the least delta v two-impulse transfer (spec 0036 section 6) in a three-body dynamics from the
    circle of `departure_radius` about the primary to the circle of `arrival_radius` about the secondary, both in the
    bodies' plane, the first counter-clockwise: a control point on the first circle at the bodies' epoch, its place
    free; an impulse; a coast until the perilune (the secondary's radial velocity zero, rising); an impulse; each burn's
    delta v and in-plane angle (TNW) free. The arrival's circle by rows after the second burn: its radius, zero radial
    velocity, the circular speed (`tolerance` [km] and `speed_tolerance` [km/s]); the objective the delta v's sum. The
    guess is `lunorbit.orbits.patched_conic`'s (in `time_of_flight` [s] where given, else its slowest), counter-clockwise about
    the secondary where `prograde`. A draft (`lunorbit.problem.ScenarioDraft`): its documents to write, review and solve;
    `two_impulse_transfer` solves it at once."""
    gm = {b.name: b.gm for b in system.universe.bodies}
    mu1, mu2 = gm[system.primary], gm[system.secondary]
    if guess is None:
        guess = conics.patched_conic(
            mu1, mu2, system.length, departure_radius, arrival_radius, time_of_flight, prograde=prograde
        )
    departure_angle, arrival_angle = _burn_angles(system, guess, departure_radius, arrival_radius, mu1, mu2)
    circle = KeplerianOrbit(
        center=system.primary,
        frame="icrf",
        semi_major_axis=fixed(departure_radius),
        eccentricity=fixed(0.0),
        inclination=fixed(0.0),
        node=fixed(0.0),
        argument_of_perigee=fixed(0.0),
        true_anomaly=tj.free(guess.departure_angle, scale=1e-3),
    )

    def burn(name: str, delta_v: float, angle: float) -> TimelineEntry:
        law = SphericalLaw(frame="tnw", in_plane=tj.free(angle, scale=1e-3), out_of_plane=fixed(0.0))
        return Impulse(name, delta_v=tj.free(delta_v, min=0.0, scale=1e-3), law=law)

    body = system.secondary
    # The coast ends at the perilune wherever the unknowns move it, so that the rows read the closest approach.
    perilune = ArcEvent.from_line(f"{body}.radial_velocity = 0 km/s rising")
    trajectory = Trajectory(
        name="transfer",
        spacecraft=system.spacecraft,
        timeline=[
            Control("parking", system.epoch, 1000.0, circle),
            burn("departure", guess.departure_delta_v, departure_angle),
            Arc("coast", system.dynamics, EndCondition(event=perilune)),
            burn("insertion", guess.arrival_delta_v, arrival_angle),
        ],
    )
    speed = math.sqrt(mu2 / arrival_radius)
    rows = [
        _row("radius", f"{body}.radius = {float(arrival_radius)!r} km @ insertion.end", tolerance),
        _row("radial_velocity", f"{body}.radial_velocity = 0 km/s @ insertion.end", speed_tolerance),
        _row("speed", f"{body}.speed = {float(speed)!r} km/s @ insertion.end", speed_tolerance),
    ]
    problem = pb.Problem(
        name="transfer",
        constraints=rows,
        objective=pb.Objective.from_line("minimise delta_v"),
        solver=pb.Solver(max_iterations=max_iterations),
    )
    note = (
        "A first guess by lunorbit.three_body.transfer_draft, to review and to solve: two impulses between a circle about\n"
        f"{system.primary} and one about {system.secondary}, by a patched conic of "
        f"{guess.departure_delta_v * 1e3:.1f} + {guess.arrival_delta_v * 1e3:.1f} m/s in "
        f"{guess.time_of_flight / 86400.0:.2f} days."
    )
    return ScenarioDraft.of(system.universe.resolved(), trajectory, problem, note)


def two_impulse_transfer(
    system: System,
    departure_radius: float,
    arrival_radius: float,
    guess: conics.PatchedConic | None = None,
    *,
    time_of_flight: float | None = None,
    prograde: bool = True,
    tolerance: float = 1e-6,
    speed_tolerance: float = 1e-9,
    rtol: float = 1e-13,
    atol: float = 1e-13,
    max_iterations: int = 100,
) -> Transfer:
    """`transfer_draft`'s guess solved as it is: the least delta v two-impulse transfer between two circles in the
    bodies' plane of a three-body dynamics. Raises NotConverged where the rows are not met or the arrival turns the
    other way than `prograde`."""
    draft = transfer_draft(
        system, departure_radius, arrival_radius, guess, time_of_flight=time_of_flight, prograde=prograde,
        tolerance=tolerance, speed_tolerance=speed_tolerance, max_iterations=max_iterations,
    )  # fmt: skip
    body = system.secondary
    solution = draft.solve(rtol=rtol, atol=atol)
    if not solution.met:
        raise NotConverged(
            f"two_impulse_transfer: stopped ({solution.stop}) after {solution.iterations} iterations, "
            f"{_violations(solution)}",
            solution,
        )
    # The arrival's sense and the time of flight from the flight at the answer: the arcs in the timeline's order.
    flight = solution.trajectory.fly(draft.universe, rtol=rtol, atol=atol, dense=False)
    coast, insertion = flight.arcs[1], flight.arcs[2]
    t = insertion.end.epoch - system.epoch
    r, v = _circle_state(system, body, t)
    x = np.asarray(insertion.end.x)
    turning = float(np.cross(x[:3] - r, x[3:] - v)[2]) > 0.0
    if turning != prograde:
        raise NotConverged(
            f"two_impulse_transfer: the arrival turns {'counter-clockwise' if turning else 'clockwise'} about {body}, "
            f"the guess the other way: give a guess of the sense asked",
            solution,
        )

    def value(path: str) -> float:
        return solution.variable(f"timeline.{path}").value

    return Transfer(
        departure_place=value("parking.orbit.true_anomaly"),
        departure_delta_v=value("departure.delta_v"),
        departure_angle=value("departure.law.in_plane"),
        time_of_flight=coast.end.epoch - coast.start.epoch,
        arrival_delta_v=value("insertion.delta_v"),
        arrival_angle=value("insertion.law.in_plane"),
        delta_v=solution.objective,
        prograde=turning,
        trajectory=solution.trajectory,
        solution=solution,
    )
