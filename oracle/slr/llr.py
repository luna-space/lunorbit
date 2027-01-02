# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The geocentric place of what is at the Moon (spec 0043 (21)) against real laser ranges to its five reflectors.

The normal points of the first quarter of 2026 by Grasse, Wettzell and Matera (154 points), each with its weather, to
the reflectors of Apollo 11, 14 and 15 and of Luna 17 and 21, each a point fixed in DE440's principal axes of the Moon.
Their light times, the air's delay and the stations' tide are `od.simulate_tracking`'s on a message of the reflector's
states about the Earth; the message's states are (21)'s, written here again in NumPy, or the plain difference of the
ephemerides. The reflectors' published coordinates are of another ephemeris' axes, so each one's three are fitted:

    python3 -I oracle/slr/fetch.py          # once, from the repository's root
    PYTHONPATH=build/release/python .venv-python/bin/python -B oracle/slr/llr.py

Seconds. Result of 2027-01-02, in centimetres:

                       the plain difference         with (21)
              points   mean    RMS after the fit    mean    RMS after the fit
    apollo11      21   1037    16.4                  -41    2.2
    apollo14      21   1037    15.5                  -40    2.7
    apollo15      71   1017    38.5                  -33    4.0
    luna17        21   1072    23.5                   -5    2.8
    luna21        20   1061    14.3                  -19    1.8
"""

import math
import os
import pathlib
import sys

import numpy as np

import lunorbit as lo
from lunorbit import od, products

HERE = pathlib.Path(os.path.abspath(__file__)).parent
ROOT = HERE.parent.parent
CACHE = ROOT / "oracle" / "cache"
sys.path.insert(0, str(HERE))
import products as solutions  # noqa: E402  the module beside this one

C2 = 299792.458**2
L_B, L_G = 1.550519768e-8, 6.969290134e-10
STATIONS = ("7845", "8834", "7941")  # Grasse, Wettzell, Matera
REFLECTORS = {  # m, in the principal axes of an earlier ephemeris of JPL's, as published
    "apollo11": (1591967.049, 690698.573, 21004.461),
    "apollo14": (1652689.369, -520998.431, -109729.869),
    "apollo15": (1554678.104, 98094.498, 765005.863),
    "luna17": (1114291.438, -781299.273, 1076059.049),
    "luna21": (1339363.598, 801870.996, 756359.260),
}


def moon_universe():
    """LAGEOS' universe with the Moon's orientation, over the quarter, and the stations of the ILRS's solution."""
    text = (HERE / "lageos.yaml").read_text(encoding="utf-8")
    for a, b in (
        ("constants:\n", "constants:\n  - oracle/cache/moon_de440_250416.tf\n"),
        ("earth_orientation:\n", "orientations:\n  - oracle/cache/moon_pa_de440_200625.bpc\nearth_orientation:\n"),
        ("\nbodies:\n", "\nbodies:\n  - name: barycentre\n    naif_id: 0\n"),
        ("axes:\n", "axes:\n  - name: pa\n    type: body_fixed\n    body: Moon\n    model: pa\n"),
        ("start: 2026-03-07", "start: 2026-01-02"),
        ("end: 2026-03-16", "end: 2026-03-30"),
    ):
        if text.count(a) != 1:
            raise ValueError(f"lageos.yaml has '{a.strip()}' {text.count(a)} times")
        text = text.replace(a, b)
    universe = lo.Universe.read(text, file="llr.yaml").resolved(str(ROOT))
    places, _, _, days = solutions.station_solution(CACHE / "slr" / "ilrsa.pos+eop.260314.v80.snx.gz", "51")
    x, y = solutions.pole_offset(ROOT / "oracle/independent/data/finals2000A_2026.txt", days) * math.pi / 648e6
    turn = np.array([[1, 0, -x], [0, 1, y], [x, -y, 1]])
    for name in STATIONS:
        universe.stations.append(universe.station_at(name, turn @ places[int(name)], axes="itrf"))
    return universe


def dot(a, b):
    return np.sum(a * b, axis=1)[:, None]


def about_earth(universe, place, epochs, geocentric):
    """A reflector's states about the Earth [km, km/s] along ICRF's axes: the ephemerides' difference, or (21)."""
    x = np.einsum("nij,j->ni", universe.transform("pa", "icrf", epochs), np.r_[place, 0.0, 0.0, 0.0])
    x = x + universe.state("Moon", epochs, center="Earth")
    if not geocentric:
        return x
    r, v = x[:, :3], x[:, 3:]
    speed = universe.state("Earth", epochs, center="barycentre")[:, 3:]
    sun = universe.state("Sun", epochs, center="Earth")[:, :3]
    gm, away = universe.bodies["Sun"].gm, np.linalg.norm(sun, axis=1)[:, None]
    turn = gm * sun / away**3  # the Earth's acceleration, the Sun's share of it
    out = r * (1.0 + L_B - L_G + gm / away / C2)
    out = out + (0.5 * speed * dot(speed, r) + r * dot(turn, r) - 0.5 * turn * dot(r, r) + v * dot(speed, r)) / C2
    return np.hstack([out, v])


def message(universe, place, epoch, geocentric):
    """Eleven states a second apart about when the light met the reflector."""
    first = lo.Epoch(lo.Epoch(epoch).utc().text(0)) - 6.0
    tags = [first + float(k) for k in range(11)]
    meta = products.OemMetadata()
    meta.object_name = meta.object_id = "REFLECTOR"
    meta.center_name, meta.ref_frame, meta.time_system = "EARTH", "GCRF", "UTC"
    meta.interpolation, meta.interpolation_degree = "LAGRANGE", 8
    texts = [t.utc().text(3).split(" ")[0] for t in tags]
    meta.start_time, meta.stop_time = texts[0], texts[-1]
    segment = products.OemSegment()
    segment.metadata = meta
    segment.set_states(texts, about_earth(universe, place, tags, geocentric))
    out = products.Oem()
    out.segments.append(segment)
    return out


def computed(universe, place, points, geocentric):
    """Each point's range as the model has it [km]."""
    out = []
    for epoch, station, light in zip(points.epochs, points.station, points.light):
        seen = od.simulate_tracking(
            message(universe, place, epoch, geocentric), station, [epoch], universe=universe,
            sigma={"laser_range": 1e-13}, light=light, troposphere=True, station_tides=True,
        )  # fmt: skip
        out.append(seen.values[0])
    return np.array(out)


def fitted(jacobian, left):
    """What is left after the place's three coordinates, and which points were used: beyond four sigmas none."""
    used = np.ones(len(left), bool)
    for _ in range(6):
        moved, *_ = np.linalg.lstsq(jacobian[used], left[used], rcond=None)
        after = left - jacobian @ moved
        used = np.abs(after) < max(4.0 * np.median(np.abs(after[used])) / 0.6745, 3e-5)
    return after, used


def main():
    universe = moon_universe()
    worst = 0.0
    print("              points   plain: mean, after the fit   with (21): mean, after the fit   [cm]")
    for name, place in REFLECTORS.items():
        files = [CACHE / "slr" / f"{name}_2026{month}.np2" for month in ("01", "02", "03")]
        points = None
        for file in files:
            try:
                more = od.Tracking.load_crd(file, sigma=1e-5, stations={n: n for n in STATIONS})
            except lo.Error as e:  # a month without one of them
                if "no station" not in str(e) and "none of" not in str(e):
                    print(f"{file.name}: {e}")
                continue
            points = more if points is None else points + more
        place = np.array(place) * 1e-3
        row = f"{name:12s} {len(points):6d}   "
        for geocentric in (False, True):
            model = computed(universe, place, points, geocentric)
            steps = np.eye(3) * 1e-2
            columns = [(computed(universe, place + step, points, geocentric) - model) / 1e-2 for step in steps]
            left = points.values - model
            after, used = fitted(np.column_stack(columns), left)
            rms = math.sqrt(np.mean(after[used] ** 2)) * 1e5
            row += f"{left.mean() * 1e5:10.1f} {rms:8.1f} ({used.sum()} used)   "
        worst = max(worst, rms)
        print(row)
    if not worst < 5.0:
        raise SystemExit(f"{worst:.1f} cm RMS: more than the 5 that the model is known to reach")


if __name__ == "__main__":
    main()
