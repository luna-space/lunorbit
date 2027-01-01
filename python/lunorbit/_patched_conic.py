# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The patched conic of a direct transfer between two bodies on circles (spec 0036 section 6), pure Python on NumPy;
`lunorbit.orbits` gives its names (`patched_conic`, `PatchedConic`, `sphere_of_influence`; spec 0042 section 4.4).

The textbook's direct transfer (Bate, Mueller and White, 1971, chapter 7): a conic about the primary from a tangential
burn to the secondary's sphere of influence (Laplace's radius), a hyperbola about the secondary from there to its
periapsis, the secondary on a circle. Lambert's problem, which was beside it here, is the engine's
(`lunorbit.orbits.lambert`).
"""

from __future__ import annotations

import dataclasses
import math

import numpy as np


@dataclasses.dataclass(frozen=True)
class PatchedConic:
    """A direct transfer's patched conic in the bodies' plane (spec 0036 section 6): the primary fixed, the secondary on
    its circle at `distance` and the rate n = sqrt( ( mu1 + mu2 ) / distance³ ), counter-clockwise; a tangential burn
    at the departure's circle, the ellipse (or hyperbola) about the primary to the secondary's sphere of influence, the
    hyperbola about the secondary to its periapsis. Angles in the bodies' plane from the secondary's direction at the
    departure, counter-clockwise; times from the departure."""

    departure_angle: float  # the departure's place about the primary [rad]
    departure_speed: float  # after the burn [km/s]
    departure_delta_v: float  # [km/s]
    sphere_time: float  # at the sphere of influence [s]
    time_of_flight: float  # at the periapsis about the secondary [s]
    sphere_angle: float  # lambda_1, the crossing's angle at the secondary from its line to the primary [rad]
    v_infinity: float  # about the secondary [km/s]
    periapsis_radius: float  # [km]
    periapsis_angle: float  # the periapsis's direction about the secondary [rad]
    prograde: bool  # the arrival counter-clockwise about the secondary
    arrival_delta_v: float  # tangential at the periapsis, to the circle there [km/s]


def sphere_of_influence(mu_primary: float, mu_secondary: float, distance: float) -> float:
    """Laplace's radius of the secondary's sphere of influence, distance ( mu2 / mu1 )^(2/5) [km]."""
    return distance * (mu_secondary / mu_primary) ** 0.4


def _kepler_time(p: float, e: float, nu: float, mu: float) -> float:
    """The time from the periapsis to the true anomaly nu (0 to pi) on a conic of parameter p and eccentricity e."""
    if e < 1.0:
        a = p / (1.0 - e * e)
        big_e = 2.0 * math.atan(math.sqrt((1.0 - e) / (1.0 + e)) * math.tan(nu / 2.0))
        return (big_e - e * math.sin(big_e)) * math.sqrt(a**3 / mu)
    if e > 1.0:
        a = p / (e * e - 1.0)
        big_f = 2.0 * math.atanh(math.sqrt((e - 1.0) / (e + 1.0)) * math.tan(nu / 2.0))
        return (e * math.sinh(big_f) - big_f) * math.sqrt(a**3 / mu)
    d = math.tan(nu / 2.0)  # Barker's equation
    return 0.5 * math.sqrt(p**3 / mu) * (d + d**3 / 3.0)


@dataclasses.dataclass(frozen=True)
class _Leg:
    signed_periapsis: float  # the periapsis radius, negative for a clockwise arrival
    sphere_time: float
    hyperbola_time: float
    departure_angle: float
    v_infinity: float
    periapsis_angle: float


def _leg(mu1: float, mu2: float, distance: float, r0: float, v0: float, lam: float) -> _Leg | None:
    """The patched conic from the speed v0 at the departure's periapsis to the sphere's crossing at lambda_1 = lam,
    in the frame where the secondary is on +x at the crossing; None where the crossing is out of reach."""
    n = math.sqrt((mu1 + mu2) / distance**3)
    rs = sphere_of_influence(mu1, mu2, distance)
    rho = np.array([-rs * math.cos(lam), rs * math.sin(lam)])
    point = np.array([distance, 0.0]) + rho
    r1 = float(np.linalg.norm(point))
    h = r0 * v0
    p = h * h / mu1
    e = p / r0 - 1.0
    if e <= 0.0:
        return None
    cos_nu = (p / r1 - 1.0) / e
    if abs(cos_nu) > 1.0:
        return None
    nu = math.acos(cos_nu)  # the outbound leg
    theta = math.atan2(point[1], point[0])
    radial = point / r1
    transverse = np.array([-radial[1], radial[0]])
    speed = math.sqrt(mu1 / p)
    v = speed * e * math.sin(nu) * radial + speed * (1.0 + e * cos_nu) * transverse
    w = v - np.array([0.0, n * distance])  # about the secondary
    if float(rho @ w) >= 0.0:
        return None  # leaving the sphere
    hm = float(rho[0] * w[1] - rho[1] * w[0])
    energy = float(w @ w) / 2.0 - mu2 / rs
    if energy <= 0.0:
        return None
    em = math.sqrt(1.0 + 2.0 * energy * hm * hm / mu2**2)
    rp = hm * hm / mu2 / (1.0 + em)
    vinf = math.sqrt(2.0 * energy)
    # The time from the crossing to the periapsis on the hyperbola; the periapsis's direction by the eccentricity
    # vector.
    a = mu2 / (2.0 * energy)
    big_f = math.acosh((1.0 + rs / a) / em)
    hyperbola_time = (em * math.sinh(big_f) - big_f) * math.sqrt(a**3 / mu2)
    evec = ((float(w @ w) - mu2 / rs) * rho - float(rho @ w) * w) / mu2
    sphere_time = _kepler_time(p, e, nu, mu1)
    return _Leg(
        signed_periapsis=math.copysign(rp, hm),
        sphere_time=sphere_time,
        hyperbola_time=hyperbola_time,
        departure_angle=theta - nu + n * sphere_time,
        v_infinity=vinf,
        periapsis_angle=math.atan2(evec[1], evec[0]) + n * sphere_time,
    )


def _root(f, a: float, b: float, fa: float, fb: float, tolerance: float) -> float:
    """A root of f in [a, b] where fa and fb differ in sign: the Illinois method."""
    side = 0
    for _ in range(200):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if fc is None:
            c = 0.5 * (a + b)
            fc = f(c)
        if abs(b - a) < tolerance or fc == 0.0:
            return c
        if (fc > 0.0) == (fb > 0.0):
            b, fb = c, fc
            if side == -1:
                fa /= 2.0
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb /= 2.0
            side = 1
    return c


def _signed_periapses(mu1: float, mu2: float, distance: float, r0: float, v0: float, lam: np.ndarray) -> np.ndarray:
    """`_leg`'s signed periapsis radius at each crossing angle of an array, NaN where the crossing is out of reach."""
    n = math.sqrt((mu1 + mu2) / distance**3)
    rs = sphere_of_influence(mu1, mu2, distance)
    h = r0 * v0
    p = h * h / mu1
    e = p / r0 - 1.0
    if e <= 0.0:
        return np.full(lam.shape, np.nan)
    rx, ry = -rs * np.cos(lam), rs * np.sin(lam)
    x = distance + rx
    r1 = np.hypot(x, ry)
    cos_nu = (p / r1 - 1.0) / e
    with np.errstate(invalid="ignore"):  # out of reach: NaN
        radial = math.sqrt(mu1 / p) * e * np.sqrt(1.0 - cos_nu * cos_nu)
    transverse = math.sqrt(mu1 / p) * (1.0 + e * cos_nu)
    wx = (radial * x - transverse * ry) / r1
    wy = (radial * ry + transverse * x) / r1 - n * distance
    hm = rx * wy - ry * wx
    energy = (wx * wx + wy * wy) / 2.0 - mu2 / rs
    with np.errstate(invalid="ignore"):
        rp = hm * hm / mu2 / (1.0 + np.sqrt(1.0 + 2.0 * energy * hm * hm / mu2**2))
        into = (rx * wx + ry * wy < 0.0) & (energy > 0.0)
    return np.where(into, np.copysign(rp, hm), np.nan)


def _crossings(mu1: float, mu2: float, distance: float, r0: float, v0: float, target: float):
    """The periapsis about the secondary less `target` on a grid of crossing angles for the speed v0: the grid, the
    values, and the places after which the sign changes."""
    grid = np.linspace(-math.pi, math.pi, 181)
    values = _signed_periapses(mu1, mu2, distance, r0, v0, grid) - target
    known = ~np.isnan(values[:-1]) & ~np.isnan(values[1:])
    return grid, values, np.flatnonzero(known & ((values[:-1] > 0.0) != (values[1:] > 0.0)))


def _arrival(mu1: float, mu2: float, distance: float, r0: float, v0: float, target: float):
    """The crossing angle lambda_1 whose periapsis about the secondary is `target` (signed: negative clockwise) for the
    speed v0, and its leg: the root of the shortest flight among those on the grid of angles; None without one."""

    def f(lam):
        leg = _leg(mu1, mu2, distance, r0, v0, lam)
        return None if leg is None else leg.signed_periapsis - target

    grid, values, places = _crossings(mu1, mu2, distance, r0, v0, target)
    best = None
    for k in places:
        # As numbers of Python's: a hundred calls on them, not on arrays.
        a, b, fa, fb = float(grid[k]), float(grid[k + 1]), float(values[k]), float(values[k + 1])
        lam = _root(f, a, b, fa, fb, 1e-13)
        leg = _leg(mu1, mu2, distance, r0, v0, lam)
        if leg is not None and (best is None or leg.sphere_time < best[1].sphere_time):
            best = (lam, leg)
    return best


def patched_conic(
    mu_primary: float,
    mu_secondary: float,
    distance: float,
    departure_radius: float,
    arrival_radius: float,
    time_of_flight: float | None = None,
    prograde: bool = True,
    speeds: int = 100,
) -> PatchedConic:
    """The direct transfer's patched conic (spec 0036 section 6) from the circle of `departure_radius` about the
    primary to the periapsis `arrival_radius` about the secondary, counter-clockwise there where `prograde`: in
    `time_of_flight` [s] from the departure to that periapsis, or by default the slowest the patched conic reaches (the
    least departure delta v). The departure's speed on a grid of `speeds` from the ellipse that just reaches the sphere
    of influence to 1.2 times the escape speed, refined by the Illinois method; at each speed the crossing angle by the
    periapsis. Raises ValueError where no such transfer is found, with the times it reaches."""
    mu1, mu2 = mu_primary, mu_secondary
    r0 = departure_radius
    target = arrival_radius if prograde else -arrival_radius
    rs = sphere_of_influence(mu1, mu2, distance)
    apoapsis = distance - rs
    low = math.sqrt(2.0 * mu1 * apoapsis / (r0 * (r0 + apoapsis)))  # the ellipse that just reaches the sphere
    high = 1.2 * math.sqrt(2.0 * mu1 / r0)

    def leg_at(v0):
        return _arrival(mu1, mu2, distance, r0, v0, target)

    def late(v0, found):
        return found[1].sphere_time + found[1].hyperbola_time - (time_of_flight or 0.0)

    def arrives(v0):
        return _crossings(mu1, mu2, distance, r0, v0, target)[2].size > 0

    grid = [float(v0) for v0 in np.linspace(low * (1.0 + 1e-9), high, speeds)]
    k = next((i for i, v0 in enumerate(grid) if arrives(v0)), None)
    side = "counter-clockwise" if prograde else "clockwise"
    if k is None:
        raise ValueError(f"patched_conic: no direct transfer to a {side} periapsis of {arrival_radius} km")
    # The slowest: the least speed with an arrival, between the grid's last speed without one and its first with.
    a, b = (grid[k - 1] if k > 0 else low), grid[k]
    while a < 0.5 * (a + b) < b:
        middle = 0.5 * (a + b)
        a, b = (a, middle) if arrives(middle) else (middle, b)
    v, found = b, leg_at(b)
    if found is None:
        raise ValueError(f"patched_conic: no direct transfer to a {side} periapsis of {arrival_radius} km")
    if time_of_flight is not None:
        # The flight's time falls with the speed: from the slowest, the first pair of speeds about the time asked.
        s1, f1, times = v, late(v, found), [late(v, found) + time_of_flight]
        v = None
        for s2 in grid[k:]:
            at = leg_at(s2) if s2 > b else None
            if at is None:
                continue
            f2 = late(s2, at)
            times.append(f2 + time_of_flight)
            if f1 > 0.0 >= f2:
                v = _root(lambda s: None if leg_at(s) is None else late(s, leg_at(s)), s1, s2, f1, f2, 1e-12)
                break
            s1, f1 = s2, f2
        if v is None:
            raise ValueError(
                f"patched_conic: no direct transfer of {time_of_flight / 86400.0:.4g} days to a {side} periapsis of "
                f"{arrival_radius} km: the patched conic reaches {min(times) / 86400.0:.4g} to "
                f"{max(times) / 86400.0:.4g} days"
            )
        found = leg_at(v)
    lam, leg = found
    vp = math.sqrt(leg.v_infinity**2 + 2.0 * mu2 / arrival_radius)
    return PatchedConic(
        departure_angle=math.remainder(float(leg.departure_angle), 2.0 * math.pi),
        departure_speed=float(v),
        departure_delta_v=float(v) - math.sqrt(mu1 / r0),
        sphere_time=float(leg.sphere_time),
        time_of_flight=float(leg.sphere_time + leg.hyperbola_time),
        sphere_angle=float(lam),
        v_infinity=leg.v_infinity,
        periapsis_radius=abs(leg.signed_periapsis),
        periapsis_angle=math.remainder(float(leg.periapsis_angle), 2.0 * math.pi),
        prograde=leg.signed_periapsis > 0.0,
        arrival_delta_v=vp - math.sqrt(mu2 / arrival_radius),
    )
