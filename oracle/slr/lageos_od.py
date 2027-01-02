# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""LAGEOS' orbit determined from real laser ranges by lunorbit (spec 0043), against the ILRS's combined orbit.

    python3 -I oracle/slr/fetch.py
    PYTHONPATH=build/gate/python .venv-python/bin/python oracle/slr/lageos_od.py --satellite 1

An independent check of what simulated data cannot show: the light time, the stations' places and the Earth's rotation,
the air of light, the tide and the field's delay against measurements of a few millimetres. The normal points are read
by od.Tracking.load_crd; the station solution's places, its published biases and the satellite's centre of mass by
station are products.py's.

The station solution's a priori places go with a pole 8.4 mas from the IERS's (the file gives both), and turn with it
into ITRF; --pole 0 0 leaves them. Negative a priori coordinates are written there with their first digit twice, which
the file's own estimates show.
"""

import argparse
import datetime as dt
import json
import math
import os
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(os.path.abspath(__file__)).parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import products

import lunorbit as lo
from lunorbit import od

MASS = {1: 406.965, 2: 405.38}  # [kg]; the radius is 0.30 m
CENTRE_OF_MASS = 0.251  # [m], where the station solution has no offset of the station's


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--satellite", type=int, default=1, choices=(1, 2))
    p.add_argument("--start", default="2026-03-09T00:00:00", help="UTC")
    p.add_argument("--days", type=float, default=3.0)
    p.add_argument("--sigma", type=float, default=0.02, help="of a range [m]")
    p.add_argument("--without", default="", help="what is left out: air,tide,bias")
    p.add_argument("--empirical", default="aT,cT,sT,cN,sN", help="the empirical accelerations estimated, '' for none")
    p.add_argument("--pole", type=float, nargs=2, help="the stations' pole less the IERS's [mas], in the files' place")
    p.add_argument("--json", type=pathlib.Path, help="the results, into this file's list")
    p.add_argument("--root", type=pathlib.Path, default=ROOT, help="the tree, for the universe's files")
    p.add_argument("--data", type=pathlib.Path, help="the downloaded files (oracle/cache/slr)")
    a = p.parse_args()
    data = a.data or a.root / "oracle" / "cache" / "slr"
    without = [w for w in a.without.split(",") if w]

    # The stations where the week's solution has them, turned from its pole to the IERS's.
    solution = data / "ilrsa.pos+eop.260314.v80.snx.gz"
    places, bias, target, days = products.station_solution(solution, str(50 + a.satellite))
    eop = a.root / "oracle" / "independent" / "data" / "finals2000A_2026.txt"
    pole = products.pole_offset(eop, days) if a.pole is None else np.array(a.pole)
    x, y = pole * math.pi / 648e6
    turn = np.array([[1, 0, -x], [0, 1, y], [x, -y, 1]])
    uni = lo.Universe.read((HERE / "lageos.yaml").read_text(), file="lageos.yaml").resolved(a.root)
    for number, place in sorted(places.items()):
        uni.stations.append(uni.station_at(str(number), turn @ place))

    first = lo.Epoch(a.start + " UTC")
    last = first + a.days * lo.DAY
    tracking = od.Tracking.load_crd(
        data / f"lageos{a.satellite}_202603.np2", sigma=a.sigma * 1e-3, stations={str(n): str(n) for n in places},
        centre_of_mass=CENTRE_OF_MASS * 1e-3,
    ).within(first, last)  # fmt: skip
    offsets = {n: bias.get(n, 0.0) * ("bias" not in without) + CENTRE_OF_MASS - target.get(n, CENTRE_OF_MASS)
               for n in map(int, tracking.stations)}  # fmt: skip
    biases = [od.Bias(str(n), "laser_range", b * 1e-3, estimated=False) for n, b in offsets.items() if b]

    orbit = products.sp3(data / f"ilrsa.orb.lageos{a.satellite}.260314.v80.sp3.gz", dt.datetime.fromisoformat(a.start))
    k = int(np.argmin(abs(orbit[0])))
    if orbit[0][k] != 0.0:
        raise SystemExit("the arc starts at one of the orbit file's epochs, every two minutes")
    x0 = uni.transform("itrf", "icrf", first) @ np.concatenate([orbit[1][k], orbit[2][k]])
    clock = time.perf_counter()
    fit = od.estimate(
        uni, first, last, tracking, x0=x0,
        mass=MASS[a.satellite], max_step=120.0, estimated=[od.Estimated(n) for n in a.empirical.split(",") if n],
        biases=biases, troposphere="air" not in without, station_tides="tide" not in without,
    )  # fmt: skip
    seconds = time.perf_counter() - clock
    left, used = np.asarray(fit.tracking.residuals) * 1e6, np.asarray(fit.tracking.used)

    print(f"LAGEOS-{a.satellite}, {a.days:g} days from {first}: {len(tracking)} normal points by "
          f"{len(set(tracking.station))} stations; their pole {pole.round(2)} mas from the IERS's")  # fmt: skip
    print(f"converged {fit.converged} in {fit.iterations} iterations, {seconds:.1f} s; {used.sum()} used, "
          f"{(~used).sum()} edited; residuals {rms(left[used]):.1f} mm RMS, "
          f"median |r| {np.median(abs(left)):.1f} mm")  # fmt: skip
    by_station = {}
    for name, s in fit.tracking.statistics.items():
        number = name.split(".")[0]
        by_station[number] = [s.measurements - s.edited, s.measurements, round(s.mean * 1e6, 1), round(s.rms * 1e6, 1)]
        print("  {}: {} of {}, mean {:.1f}, rms {:.1f} mm".format(number, *by_station[number]))

    # Against the ILRS's orbit, along the orbit's own axes.
    inside = (orbit[0] >= 0) & (orbit[0] <= a.days * 86400)
    epochs = lo.time.Epochs(first, orbit[0][inside])
    x = fit.state(epochs)
    theirs = np.einsum("nij,nj->ni", uni.rotation("itrf", "icrf", epochs), orbit[1][inside])
    rtn = np.einsum("nij,nj->ni", lo.orbits.rtn_axes(x), x[:, :3] - theirs) * 1e6
    apart = [round(rms(rtn[:, i]), 1) for i in range(3)]
    print("against the ILRS's orbit [mm RMS]: R {}, T {}, N {}".format(*apart))
    if a.json:
        results = json.loads(a.json.read_text()) if a.json.exists() else []
        results.append({
            "satellite": a.satellite, "start": a.start, "days": a.days, "without": without, "empirical": a.empirical,
            "lunorbit": lo.__version__, "points": len(tracking), "used": int(used.sum()),
            "rms_mm": round(rms(left[used]), 1), "median_mm": round(float(np.median(abs(left))), 1),
            "orbit_rtn_mm": apart, "stations": by_station, **({"pole": a.pole} if a.pole else {}),
        })  # fmt: skip
        a.json.write_text(json.dumps(results, indent=1) + "\n")


if __name__ == "__main__":
    main()
