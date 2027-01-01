#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Generates src/lunorbit-dynamics/include/lunorbit/dynamics/stormer_cowell_tableau.hpp (spec 0013 (3), (4), (6)).

The coefficients of the Stormer-Cowell method with Adams velocities, for orders k = 4 .. 14, in exact rational
arithmetic (fractions), rounded once to double (float( Fraction ) rounds correctly):

  predictor nodes  s = 0, -1, ..., -(k-1)     (a_n, a_n-1, ..., a_n-k+1; k values)
  corrector nodes  s = 1, 0, ..., -(k-1)      (a_n+1, a_n, ..., a_n+1-k; k + 1 values)

with l_q the Lagrange basis on the nodes, in units of the step h:

  (3) Stormer   p_q = int_-1^1 ( 1 - |s| ) l_q( s ) ds   (predictor nodes)
      Cowell    c_q = int_-1^1 ( 1 - |s| ) l_q( s ) ds   (corrector nodes)
  (4) Bashforth b_q = int_0^1 l_q( s ) ds                (predictor nodes)
      Moulton   m_q = int_0^1 l_q( s ) ds                (corrector nodes)
  (6) velocity  V_q( theta ) = int_0^theta l_q( s ) ds   (corrector nodes)
      position  D_q( theta ) = P_q( theta ) - theta P_q( 1 ),  P_q( theta ) = int_0^theta ( theta - s ) l_q( s ) ds

Where the rounded Cowell weights' first moment sum_q c_q ( 1 - q ), exactly 0, exceeds 2e-17 (k >= 9), the weights move
by one or two ulps so that it is about 1e-18 in exact arithmetic (spec 0013, "Round-off"). Rounded once, it reaches
1e-15 for k >= 12, which acts on r like a damping h 1e-15 da/dt and makes the energy drift linearly with the number of
steps.

Usage: gen_stormer_cowell.py [--check] <header path>
"""
import math
import sys
from fractions import Fraction

MIN_ORDER = 4
MAX_ORDER = 14


def poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def lagrange(nodes, q):
    """Monomial coefficients (ascending) of the Lagrange basis polynomial of node q."""
    p = [Fraction(1)]
    den = Fraction(1)
    for j, s in enumerate(nodes):
        if j != q:
            p = poly_mul(p, [Fraction(-s), Fraction(1)])
            den *= nodes[q] - s
    return [c / den for c in p]


def integral(p, a, b):
    """int_a^b p( s ) ds."""
    return sum(c * (Fraction(b) ** (j + 1) - Fraction(a) ** (j + 1)) / (j + 1) for j, c in enumerate(p))


def hat_integral(p):
    """int_-1^1 ( 1 - |s| ) p( s ) ds: int_0^1 ( 1 - s ) ( p( s ) + p( -s ) ) ds."""
    total = Fraction(0)
    for j, c in enumerate(p):
        # int_0^1 ( 1 - s ) s^j ds = 1 / ( ( j + 1 ) ( j + 2 ) ), twice for even j, zero for odd j
        if j % 2 == 0:
            total += 2 * c / ((j + 1) * (j + 2))
    return total


def tuned_cowell(exact):
    """Correctly rounded Cowell weights, then single-ulp moves (greedy) that shrink the exact first moment."""
    w = [float(c) for c in exact]
    total = sum(exact)  # exactly 1

    def moments(ws):
        return (sum(Fraction(c) * (1 - q) for q, c in enumerate(ws)),
                sum(Fraction(c) for c in ws) - total)

    first, zeroth = moments(w)
    if abs(first) <= Fraction(2, 10**17):
        return w  # already harmless: correctly rounded weights stay as they are
    zeroth_limit = max(abs(zeroth), Fraction(2) ** -52)
    while abs(first) > Fraction(1, 10**18):
        best = None
        for q in range(len(w)):
            if q == 1:
                continue  # node 0: no effect on the first moment
            for direction in (math.inf, -math.inf):
                trial = list(w)
                trial[q] = math.nextafter(w[q], direction)
                f1, f0 = moments(trial)
                if abs(f0) <= zeroth_limit and (best is None or abs(f1) < best[0]):
                    best = (abs(f1), trial)
        if best is None or best[0] >= abs(first):
            break
        w = best[1]
        first, zeroth = moments(w)
    return w


def order_tableau(k):
    pred = [-q for q in range(k)]
    corr = [1 - q for q in range(k + 1)]
    lp = [lagrange(pred, q) for q in range(k)]
    lc = [lagrange(corr, q) for q in range(k + 1)]
    stormer = [hat_integral(l) for l in lp]
    cowell = [hat_integral(l) for l in lc]
    bashforth = [integral(l, 0, 1) for l in lp]
    moulton = [integral(l, 0, 1) for l in lc]
    velocity = []
    position = []
    for l in lc:
        v = [Fraction(0)] + [c / (j + 1) for j, c in enumerate(l)]  # theta^0 .. theta^(k+1)
        p = [Fraction(0), Fraction(0)] + [c / ((j + 1) * (j + 2)) for j, c in enumerate(l)]  # .. theta^(k+2)
        p1 = sum(p)
        p[1] -= p1
        velocity.append(v)
        position.append(p)
    return dict(stormer=stormer, cowell=tuned_cowell(cowell), bashforth=bashforth, moulton=moulton,
                velocity=velocity, position=position)


def literal(x):
    f = x if isinstance(x, float) else float(x)
    if f == 0.0:
        return "0.0"
    r = repr(f)
    return r if ("e" in r or "." in r) else r + ".0"


def row(values):
    """Leading values; the rest of the array is zero."""
    return "{ " + ", ".join(literal(v) for v in values) + " }"


def render():
    out = []
    w = out.append
    w("// SPDX-License-Identifier: MPL-2.0")
    w("// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the"
      " MPL was")
    w("// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.")
    w("#pragma once")
    w("// Generated by tools/gen_stormer_cowell.py from exact rationals; do not edit (spec 0013 (3), (4), (6)).")
    w("// Coefficients of the Stormer-Cowell method with Adams velocities for orders k = %d .. %d, each rounded once"
      % (MIN_ORDER, MAX_ORDER))
    w("// to double. Index q counts back from the newest acceleration: the predictor's q = 0 is a_n, the")
    w("// corrector's and the dense output's q = 0 is a_n+1. Polynomials in theta are ascending powers. Entries")
    w("// beyond the order are zero. For k >= 9 the Cowell weights are moved by up to 2 ulps so that their first")
    w("// moment is about 1e-18 (spec 0013, \"Round-off\").")
    w("// Tier K (ADR-0025): plain data; device code receives a Tableau by reference, never this table.")
    w("")
    w("#include <array>")
    w("")
    w("namespace lunorbit::dynamics::stormer_cowell")
    w("{")
    w("")
    w("inline constexpr int min_order = %d;" % MIN_ORDER)
    w("inline constexpr int max_order = %d;" % MAX_ORDER)
    w("")
    w("struct Tableau")
    w("{")
    w("    int order{ 0 };                                // k")
    w("    std::array< double, max_order > stormer{};     // p_q, q < k, eq. (3)")
    w("    std::array< double, max_order + 1 > cowell{};  // c_q, q <= k, eq. (3)")
    w("    std::array< double, max_order > bashforth{};   // b_q, q < k, eq. (4)")
    w("    std::array< double, max_order + 1 > moulton{}; // m_q, q <= k, eq. (4)")
    w("    // V_q( theta ) = sum_j velocity[q][j] theta^j, D_q( theta ) = sum_j position[q][j] theta^j (eq. (6))")
    w("    std::array< std::array< double, max_order + 2 >, max_order + 1 > velocity{};")
    w("    std::array< std::array< double, max_order + 3 >, max_order + 1 > position{};")
    w("};")
    w("")
    w("// clang-format off")
    w("// NOLINTBEGIN(modernize-use-std-numbers): rationals that happen to be close to constants")
    w("inline constexpr std::array< Tableau, max_order - min_order + 1 > tableaux{ {")
    for k in range(MIN_ORDER, MAX_ORDER + 1):
        t = order_tableau(k)
        w("    // k = %d" % k)
        w("    Tableau{ .order = %d," % k)
        w("             .stormer = %s," % row(t["stormer"]))
        w("             .cowell = %s," % row(t["cowell"]))
        w("             .bashforth = %s," % row(t["bashforth"]))
        w("             .moulton = %s," % row(t["moulton"]))
        w("             .velocity = { {")
        for q in range(k + 1):
            w("                 %s," % row(t["velocity"][q]))
        w("             } },")
        w("             .position = { {")
        for q in range(k + 1):
            w("                 %s," % row(t["position"][q]))
        w("             } } },")
    w("} };")
    w("// NOLINTEND(modernize-use-std-numbers)")
    w("// clang-format on")
    w("")
    w("} // namespace lunorbit::dynamics::stormer_cowell")
    return "\n".join(out) + "\n"


def main(argv):
    check = "--check" in argv
    paths = [a for a in argv[1:] if a != "--check"]
    if len(paths) != 1:
        print(__doc__)
        return 2
    text = render()
    if check:
        with open(paths[0], encoding="utf-8") as f:
            if f.read() != text:
                print(f"{paths[0]} is not current: run tools/gen_stormer_cowell.py {paths[0]}")
                return 1
        return 0
    with open(paths[0], "w", encoding="utf-8") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
