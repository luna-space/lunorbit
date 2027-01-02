# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""References for the troposphere of the stations' signals (spec 0043), written to data/troposphere_reference.txt:

- `air`: the climate's zenith delays and refractivity, and `delay`: a way's delay, from the published formulas and
  tables (Collins 1999; Niell 1996) in mpmath, coded apart from lunorbit's;
- `traced`: the hydrostatic delay over its zenith value of a ray traced through the U.S. Standard Atmosphere 1976 on a
  sphere, Snell's law and nothing of a mapping function;
- `bent`: how much higher a far source is seen, a ray traced through the reference atmosphere of ITU-R P.453
  (315e-6 exp( -h / 7.35 km )).

Run: PYTHONPATH=oracle/independent .venv-oracle/bin/python oracle/independent/gen_troposphere_reference.py"""

import math
import pathlib

import numpy as np
from mpmath import cos, mp, mpf, pi, sin

mp.dps = 30
OUT = pathlib.Path(__file__).resolve().parent / "data" / "troposphere_reference.txt"
LATITUDES = [15, 30, 45, 60, 75]
# Collins: mean and amplitude of P [hPa], T [K], e [hPa], beta [K/m], lambda at each latitude.
CLIMATE = {
    "P": (["1013.25", "1017.25", "1015.75", "1011.75", "1013.00"], ["0", "-3.75", "-2.25", "-1.75", "-0.50"]),
    "T": (["299.65", "294.15", "283.15", "272.15", "263.65"], ["0", "7", "11", "15", "14.5"]),
    "e": (["26.31", "21.79", "11.66", "6.78", "4.11"], ["0", "8.85", "7.24", "5.36", "3.39"]),
    "beta": (["6.30e-3", "6.05e-3", "5.58e-3", "5.39e-3", "4.53e-3"], ["0", "0.25e-3", "0.32e-3", "0.81e-3", "0.62e-3"]),
    "lambda": (["2.77", "3.15", "2.57", "1.81", "1.55"], ["0", "0.33", "0.46", "0.74", "0.30"]),
    # Niell: the hydrostatic mapping's a, b, c and the wet one's.
    "ha": (["1.2769934e-3", "1.2683230e-3", "1.2465397e-3", "1.2196049e-3", "1.2045996e-3"],
           ["0", "1.2709626e-5", "2.6523662e-5", "3.4000452e-5", "4.1202191e-5"]),
    "hb": (["2.9153695e-3", "2.9152299e-3", "2.9288445e-3", "2.9022565e-3", "2.9024912e-3"],
           ["0", "2.1414979e-5", "3.0160779e-5", "7.2562722e-5", "11.723375e-5"]),
    "hc": (["62.610505e-3", "62.837393e-3", "63.721774e-3", "63.824265e-3", "64.258455e-3"],
           ["0", "9.0128400e-5", "4.3497037e-5", "84.795348e-5", "170.37206e-5"]),
    "wa": (["5.8021897e-4", "5.6794847e-4", "5.8118019e-4", "5.9727542e-4", "6.1641693e-4"], ["0"] * 5),
    "wb": (["1.4275268e-3", "1.5138625e-3", "1.4572752e-3", "1.5007428e-3", "1.7599082e-3"], ["0"] * 5),
    "wc": (["4.3472961e-2", "4.6729510e-2", "4.3908931e-2", "4.4626982e-2", "5.4736038e-2"], ["0"] * 5),
}  # fmt: skip


def value(name, latitude, day):
    """A tabulated quantity at a latitude [deg] on a day of the year."""
    phi = min(max(abs(mpf(latitude)), 15), 75)
    k = min(int((phi - 15) // 15), 3)
    w = (phi - LATITUDES[k]) / 15
    mean, amplitude = ((1 - w) * mpf(row[k]) + w * mpf(row[k + 1]) for row in CLIMATE[name])
    shift = mpf("365.25") / 2 if latitude < 0 else 0
    return mean - amplitude * cos(2 * pi * (mpf(day) - 28 - shift) / mpf("365.25"))


def marini(s, a, b, c):
    return (1 + a / (1 + b / (1 + c))) / (s + a / (s + b / (s + c)))


def air(latitude, height, day):
    """The zenith delays [m] and the refractivity at a height [km]."""
    P, T, e, beta, lam = (value(n, latitude, day) for n in ("P", "T", "e", "beta", "lambda"))
    R, gm, g, k1, k2 = mpf("287.054"), mpf("9.784"), mpf("9.80665"), mpf("77.604"), mpf(382000)
    fall = 1 - beta * mpf(height) * 1000 / T
    dry = k1 * R * P / gm / 10**6 * fall ** (g / (R * beta))
    wet = k2 * R / ((lam + 1) * gm - beta * R) * e / T / 10**6 * fall ** ((lam + 1) * g / (R * beta) - 1)
    pressure, vapour, temperature = P * fall ** (g / (R * beta)), e * fall ** ((lam + 1) * g / (R * beta)), T * fall
    return dry, wet, (k1 * pressure / temperature + k2 * vapour / temperature**2) / 10**6


def delay(latitude, height, day, elevation):
    """A way's delay [m] at an elevation [deg]."""
    dry, wet, _ = air(latitude, height, day)
    s = sin(mpf(elevation) * pi / 180)
    m = marini(s, *(value(n, latitude, day) for n in ("ha", "hb", "hc")))
    m += (1 / s - marini(s, mpf("2.53e-5"), mpf("5.49e-3"), mpf("1.14e-3"))) * mpf(height)
    return dry * m + wet * marini(s, *(value(n, latitude, day) for n in ("wa", "wb", "wc")))


def standard_density(h):
    """The U.S. Standard Atmosphere 1976 [kg/m^3] at geometric heights [km] to 84 km (held to its law above)."""
    H = 6356.766 * h / (6356.766 + h)
    base = [0.0, 11.0, 20.0, 32.0, 47.0, 51.0, 71.0]
    rate = [-6.5, 0.0, 1.0, 2.8, 0.0, -2.8, -2.0]
    t, p = 288.15, 101325.0
    out = np.zeros_like(h)
    for k, (b, l) in enumerate(zip(base, rate)):
        top = base[k + 1] if k + 1 < len(base) else 1e9
        here = (H >= b) & (H < top)
        x = H[here] - b
        temperature = t + l * x
        out[here] = (p * np.exp(-34.163195 * x / t) if l == 0 else p * (t / temperature) ** (34.163195 / l)) / (
            287.05287 * temperature)  # fmt: skip
        if top < 1e9:
            x = top - b
            p = p * math.exp(-34.163195 * x / t) if l == 0 else p * (t / (t + l * x)) ** (34.163195 / l)
            t += l * x
    return out


def traced(apparent, n, heights):
    """A ray that leaves at an apparent elevation [deg]: its extra length (the optical path less the chord to where it
    leaves the air) [km] and its bending [rad], by Snell's law on a sphere, n r cos( e ) constant."""
    R = 6378.137
    r = R + heights
    c = n[0] * r[0] * math.cos(math.radians(apparent)) / (n * r)
    s = np.sqrt(1 - c**2)
    path = np.trapezoid(n / s, heights)
    turn = np.trapezoid(c / (s * r), heights)  # the angle at the centre
    chord = math.sqrt(r[0] ** 2 + r[-1] ** 2 - 2 * r[0] * r[-1] * math.cos(turn))
    bend = -np.trapezoid(np.gradient(n, heights) / n * c / s, heights)
    true = math.asin((r[-1] * math.cos(turn) - r[0]) / chord)  # the chord's elevation
    return path - chord, bend, math.degrees(true)


def main():
    lines = [
        "# The troposphere of a station's signals (gen_troposphere_reference.py)",
        "# air LATITUDE[deg] HEIGHT[km] DAY HYDROSTATIC[m] WET[m] REFRACTIVITY",
        "# delay LATITUDE[deg] HEIGHT[km] DAY ELEVATION[deg] DELAY[m]",
        "# traced ELEVATION[deg] RATIO            (the hydrostatic delay over the zenith's)",
        "# bent ELEVATION[deg] ANGLE[rad]         (at a refractivity of 315e-6)",
    ]
    for latitude, height, day in [(45, 0, 28), (67.857, 0.402, 60), (-31.802, 0.022, 60), (5, 1.5, 200),
                                  (-80, 0.1, 210.625), (52.5, 2.8, 300.5)]:  # fmt: skip
        dry, wet, n = air(latitude, height, day)
        lines.append(f"air {latitude} {height} {day} {mp.nstr(dry, 17)} {mp.nstr(wet, 17)} {mp.nstr(n, 17)}")
        for elevation in (3, 5, 10, 30, 90):
            lines.append(f"delay {latitude} {height} {day} {elevation} {mp.nstr(delay(latitude, height, day, elevation), 17)}")
    # Fine near the ground, where a low ray turns most.
    heights = np.concatenate([np.linspace(0, 1, 400001) ** 2 * 86.0])
    standard = 1 + 77.604e-6 * 2.8705287 * standard_density(heights)  # k1 p / T = k1 R rho, in hPa
    zenith, _, _ = traced(90.0, standard, heights)
    far = np.linspace(0, 1, 400001) ** 2 * 150.0
    reference = 1 + 315e-6 * np.exp(-far / 7.35)
    for elevation in (3, 5, 7, 10, 20, 45):
        # The apparent elevation whose ray has this true one.
        apparent = float(elevation)
        for _ in range(30):
            apparent += elevation - traced(apparent, standard, heights)[2]
        lines.append(f"traced {elevation} {traced(apparent, standard, heights)[0] / zenith:.9g}")
        apparent = float(elevation)
        for _ in range(30):
            apparent = elevation + math.degrees(traced(apparent, reference, far)[1])
        lines.append(f"bent {elevation} {math.radians(apparent - elevation):.9g}")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"{OUT.name}: {len(lines)} lines")


if __name__ == "__main__":
    main()
