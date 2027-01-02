# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""References for laser ranges, in mpmath (30 digits), each from another form than the engine's:

- the optical zenith delay: the group refractivity as the derivative of the phase refractivity's dispersion (Ciddor
  1996; Owens 1967 for the vapour) in the place of its expanded form, put into Mendes and Pavlis' (2004) site function;
- the mapping FCULa (Mendes et al. 2002) as a continued fraction from its innermost term;
- the delay by the Earth's field: the refractivity 2 gm / ( c^2 r ) integrated along the straight way;
- the station's solid tide: h_n V_n / g upwards and l_n grad V_n / g across, from the tidal potential of degree 2 and 3
  by numerical derivatives along north and east.

    .venv-oracle/bin/python oracle/independent/gen_laser_reference.py oracle/independent/data/laser_reference.txt

The published test case of the IERS Conventions' routines (McDonald Observatory, 532 nm, 38 deg) is checked on the way.
"""

import sys

import mpmath as mp

mp.mp.dps = 30


def refractivity(s, k=(238.0185, 19990.975, 57.362, 579.55174)):
    """The dry air's phase refractivity by the wave number [um^-1], with its CO2 factor (375 ppm), in its scale."""
    k0, k1, k2, k3 = map(lambda x: mp.mpf(repr(x)), k)
    return mp.mpf("0.99995995") * mp.mpf("0.01") * (k1 / (k0 - s**2) + k3 / (k2 - s**2))


def vapour_refractivity(s):
    w = [mp.mpf(x) for x in ("295.235", "2.6422", "-0.032380", "0.004028")]
    return mp.mpf("0.003101") * sum(c * s ** (2 * i) for i, c in enumerate(w))


def group(n, s):
    return n(s) + s * mp.diff(n, s)


def vapour_pressure(p, t, humidity):
    c = t - mp.mpf("273.15")
    factor = mp.mpf("1.0016") + mp.mpf("3.15e-6") * p - mp.mpf("0.074") / p
    return humidity / 100 * factor * mp.mpf("6.112") * mp.exp(mp.mpf("17.62") * c / (mp.mpf("243.12") + c))


def zenith(um, p, e, latitude, metres):
    s = 1 / um
    dry, moist = group(refractivity, s), group(vapour_refractivity, s)
    site = 1 - mp.mpf("0.00266") * mp.cos(2 * latitude) - mp.mpf("2.8e-7") * metres
    vapour = mp.mpf("1e-4") * (mp.mpf("5.316") * moist - mp.mpf("3.759") * dry)
    return (mp.mpf("0.002416579") * dry * p + vapour * e) / site


def mapping(t, latitude, metres, sine):
    rows = (("12100.8e-7", "1729.5e-9", "319.1e-7", "-1847.8e-11"),
            ("30496.5e-7", "234.4e-8", "-103.5e-6", "-185.6e-10"),
            ("6877.7e-5", "197.2e-7", "-345.8e-5", "106.0e-9"))  # fmt: skip
    a = [mp.mpf(r[0]) + mp.mpf(r[1]) * (t - mp.mpf("273.15")) + mp.mpf(r[2]) * mp.cos(latitude) + mp.mpf(r[3]) * metres
         for r in rows]  # fmt: skip

    def fraction(x):
        inner = x + a[2]
        for c in (a[1], a[0]):
            inner = x + c / inner
        return inner

    return fraction(mp.mpf(1)) / fraction(sine)


def field_delay(gm, a, b):
    c = mp.mpf("299792.458")
    way = [y - x for x, y in zip(a, b)]
    d = mp.sqrt(sum(w * w for w in way))

    def slow(s):
        return 2 * gm / c**2 / mp.sqrt(sum((x + w * s) ** 2 for x, w in zip(a, way)))

    return d * mp.quad(slow, mp.linspace(0, 1, 9)), d


def tide(station, body, ratio):
    """From V_n = gm_b r^n / R^(n + 1) P_n, with g = gm / Re^2, at the Earth's radius Re."""
    radius = mp.mpf("6378.1366")
    r = mp.sqrt(sum(x * x for x in station))
    up = [x / r for x in station]
    distance = mp.sqrt(sum(x * x for x in body))
    towards = [x / distance for x in body]
    flat = mp.sqrt(up[0] ** 2 + up[1] ** 2)
    east = [-up[1] / flat, up[0] / flat, mp.mpf(0)]
    north = [up[1] * east[2] - up[2] * east[1], up[2] * east[0] - up[0] * east[2], up[0] * east[1] - up[1] * east[0]]
    p2 = (3 * up[2] ** 2 - 1) / 2
    numbers = {2: (mp.mpf("0.6078") - mp.mpf("0.0006") * p2, mp.mpf("0.0847") + mp.mpf("0.0002") * p2),
               3: (mp.mpf("0.292"), mp.mpf("0.015"))}  # fmt: skip

    def height(n, along, angle):  # the equilibrium tide V_n / g, where the vertical has turned by `angle`
        u = [mp.cos(angle) * x + mp.sin(angle) * y for x, y in zip(up, along)]
        cosine = sum(x * y for x, y in zip(u, towards))
        return ratio * radius * (radius / distance) ** (n + 1) * mp.legendre(n, cosine)

    out = [mp.mpf(0)] * 3
    for n, (h, love) in numbers.items():
        parts = ((up, h * height(n, north, 0)), (north, love * mp.diff(lambda q, n=n: height(n, north, q), 0)),
                 (east, love * mp.diff(lambda q, n=n: height(n, east, q), 0)))  # fmt: skip
        for axis, size in parts:
            out = [o + size * x for o, x in zip(out, axis)]
    return out


def main():
    degree = mp.pi / 180
    f = mp.mpf
    # The Conventions' case: the vapour's pressure is given there.
    lat, metres = f("30.67166667") * degree, f("2010.344")
    slant = zenith(f("0.532"), f("798.4188"), f("14.322"), lat, metres)
    slant *= mapping(f("300.15"), lat, metres, mp.sin(38 * degree))
    if abs(slant - f("3.136995")) > 1e-6:
        raise SystemExit(f"the Conventions' test case: {slant}")
    lines = ["# What laser ranges need, in mpmath (oracle/independent/gen_laser_reference.py)"]
    lines.append(
        "# air: wavelength [um] p [hPa] T [K] humidity [%] latitude [rad] height [km] sine: zenith, slant [km]"
    )
    for um, p, t, h, la, he, el in (("0.532", "798.4188", "300.15", "40", "0.535", "2.010344", "38"),
                                    ("0.532", "1013.25", "288.15", "60", "-0.55", "0.1", "10"),
                                    ("1.064", "1005.1", "275.0", "85", "0.86", "0.08", "20"),
                                    ("0.355", "915.0", "262.0", "30", "0.2", "0.9", "55"),
                                    ("0.847", "620.0", "280.0", "10", "-1.2", "4.0", "89")):  # fmt: skip
        um, p, t, h, la, he, sine = f(um), f(p), f(t), f(h), f(la), f(he), mp.sin(f(el) * degree)
        z = zenith(um, p, vapour_pressure(p, t, h), la, 1000 * he) / 1000
        values = (um, p, t, h, la, he, sine, z, z * mapping(t, la, 1000 * he, sine))
        lines.append("air " + " ".join(mp.nstr(x, 20) for x in values))
    lines.append("# field: gm r1 r2 d [km], the delay [km]")
    gm = f("398600.4418")
    for a, b in (((6378, 0, 0), (12000, 3000, 1000)),
                 ((3000, 4000, 3900), (-2000, 9000, 20000)),
                 ((0, 6371, 0), (40000, 12000, 0))):  # fmt: skip
        a, b = [f(x) for x in a], [f(x) for x in b]
        delay, d = field_delay(gm, a, b)
        r1, r2 = (mp.sqrt(sum(x * x for x in v)) for v in (a, b))
        lines.append("field " + " ".join(mp.nstr(x, 20) for x in (gm, r1, r2, d, delay)))
    lines.append("# tide: station x y z, body x y z [km], mass ratio: displacement x y z [km]")
    moon, sun = f("0.0123000371"), f("332946.0482")
    for s, b, ratio in (((4075.5, 931.8, 4801.6), (300000, 200000, 100000), moon),
                        ((-2389.0, 5043.3, -3078.5), (-250000, 260000, -90000), moon),
                        ((1130.7, -4831.4, 3994.1), (1.2e8, 8.0e7, 3.0e7), sun),
                        ((5085.4, 2668.3, -2768.7), (-1.0e8, -1.0e8, 4.0e7), sun)):  # fmt: skip
        s, b = [f(x) for x in s], [f(x) for x in b]
        lines.append("tide " + " ".join(mp.nstr(x, 20) for x in (*s, *b, ratio, *tide(s, b, ratio))))
    text = "\n".join(lines) + "\n"
    with open(sys.argv[1], "w", encoding="utf-8") as out:
        out.write(text)
    print(text)


if __name__ == "__main__":
    main()
