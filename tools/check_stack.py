#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""On-board stack budget check (ADR-0025).

Reads the call graphs that GCC writes with -fcallgraph-info=su (one .ci file in VCG format next to each object
file) for the stack probes in src/lunorbit-dynamics/tests/stack/stack_probe.cpp. For every probe entry point
lunorbit::stack_probe::<name>_<C> it adds up the frames of the deepest call chain and checks the sum against the
budget.

The check fails on recursion, unbounded dynamic frames, missing probes, and calls to anything outside the
translation unit other than the C library leaves in LIBRARY_LEAVES. Those leaves are not in the call graph; each
call to one is counted at LIBRARY_ALLOWANCE bytes. An indirect call shows up as a call to an unknown external
and fails too.

Usage: check_stack.py --budget BYTES --columns 8,16,24 --probes copropagation,staggered OBJECT_OR_CI_FILE...
"""
import argparse
import dataclasses
import pathlib
import re
import sys

# C library functions that never call back into lunorbit code, and the stack counted for each call to one of them.
LIBRARY_LEAVES = {
    "memcpy", "memmove", "memset", "__memcpy_chk", "__memmove_chk", "__memset_chk",  # with _FORTIFY_SOURCE
    "__assert_fail", "__stack_chk_fail",
    "sqrt", "cbrt", "hypot", "pow", "exp", "expm1", "log", "log1p", "log10",
    "sin", "cos", "sincos", "tan", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh",
    "floor", "ceil", "trunc", "round", "fmod", "remainder", "fabs", "ldexp", "frexp", "modf", "fma",
}
LIBRARY_ALLOWANCE = 1024

STRING = r'"((?:[^"\\]|\\.)*)"'
NODE = re.compile(r"^node: \{ title: " + STRING + r" label: " + STRING + r"(?: shape : (\w+))? \}$")
EDGE = re.compile(r"^edge: \{ sourcename: " + STRING + r" targetname: " + STRING + r"(?: label: " + STRING + r")? \}$")
FRAME = re.compile(r"^(\d+) bytes \(([a-z,]+)\)$")
ENTRY = re.compile(r"^double lunorbit::stack_probe::([a-z_]+)_(\d+)\(")


@dataclasses.dataclass
class Node:
    name: str  # demangled signature, or the symbol of an external function
    frame: int | None  # None for functions outside the translation unit
    kind: str  # static, dynamic,bounded or dynamic; "" for externals
    calls: list[str] = dataclasses.field(default_factory=list)


def read_graph(paths):
    nodes: dict[str, Node] = {}
    edges: list[tuple[str, str]] = []
    for path in paths:
        for line in path.read_text().splitlines():
            if m := NODE.match(line):
                title, label, shape = m.groups()
                lines = label.split("\\n")
                frame = FRAME.match(lines[-1]) if len(lines) > 1 else None
                if shape == "triangle":
                    # An alias (a complete-object constructor for its base-object form): no frame of its own, the
                    # stack of its target.
                    nodes[title] = Node(name=lines[0], frame=0, kind="static")
                elif shape == "ellipse" or frame is None:
                    nodes.setdefault(title, Node(name=title, frame=None, kind=""))
                else:
                    nodes[title] = Node(name=lines[0], frame=int(frame.group(1)), kind=frame.group(2))
            elif m := EDGE.match(line):
                edges.append((m.group(1), m.group(2)))
    for source, target in edges:
        nodes.setdefault(target, Node(name=target, frame=None, kind=""))
        nodes[source].calls.append(target)
    return nodes


class Analysis:
    def __init__(self, nodes):
        self.nodes = nodes
        self.memo: dict[str, tuple[int, list[str]]] = {}
        self.problems: list[str] = []

    def deepest(self, title: str, path: tuple[str, ...] = ()) -> tuple[int, list[str]]:
        """Stack of the deepest chain from title, and that chain."""
        if title in self.memo:
            return self.memo[title]
        node = self.nodes[title]
        if title in path:
            self.problems.append(f"recursion through {short(node.name)}")
            return 0, []
        if node.frame is None:
            if node.name not in LIBRARY_LEAVES:
                self.problems.append(f"call outside the translation unit or indirect call: {node.name}")
            result = LIBRARY_ALLOWANCE, [title]
        else:
            if node.kind == "dynamic":
                self.problems.append(f"unbounded dynamic frame: {short(node.name)}")
            below, chain = max((self.deepest(c, path + (title,)) for c in set(node.calls)), default=(0, []))
            result = node.frame + below, [title, *chain]
        self.memo[title] = result
        return result


def short(name: str, width: int = 110) -> str:
    name = re.sub(r" \[with .*\]$", "", name)
    return name if len(name) <= width else name[: width - 3] + "..."


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--budget", type=int, required=True, help="bytes per probe")
    parser.add_argument("--columns", required=True, help="comma-separated local capacities C that must be probed")
    parser.add_argument("--probes", required=True, help="comma-separated probe names that must be present")
    parser.add_argument("--verbose", action="store_true", help="print the deepest chain of every probe")
    parser.add_argument("files", nargs="+", type=pathlib.Path, help=".ci files, or the object files beside them")
    args = parser.parse_args()

    paths = [f.with_suffix(".ci") if f.suffix == ".o" else f for f in args.files]
    missing_files = [str(p) for p in paths if not p.is_file()]
    if missing_files:
        print("no call graph (build with -fcallgraph-info=su):", ", ".join(missing_files))
        return 1
    nodes = read_graph(paths)
    analysis = Analysis(nodes)

    results: dict[tuple[str, int], tuple[int, list[str]]] = {}
    for title, node in nodes.items():
        if m := ENTRY.match(node.name):
            results[(m.group(1), int(m.group(2)))] = analysis.deepest(title)

    failed = False
    expected = {(p, int(c)) for p in args.probes.split(",") for c in args.columns.split(",")}
    for probe, c in sorted(expected - results.keys()):
        print(f"missing probe: lunorbit::stack_probe::{probe}_{c}")
        failed = True

    print(f"On-board stack budget (ADR-0025): {args.budget:,} bytes per call; C library leaf calls counted at "
          f"{LIBRARY_ALLOWANCE:,} bytes")
    print(f"{'probe':<16}{'C':>4}{'worst case':>14}{'of budget':>11}")
    for (probe, c), (total, chain) in sorted(results.items()):
        over = total > args.budget
        failed |= over
        print(f"{probe:<16}{c:>4}{total:>12,} B{100 * total / args.budget:>10.0f}%{'  OVER BUDGET' if over else ''}")
        if over or args.verbose:
            for title in chain:
                node = nodes[title]
                frame = LIBRARY_ALLOWANCE if node.frame is None else node.frame
                print(f"    {frame:>8,} B  {short(node.name)}")

    for probe in sorted({p for p, _ in results}):
        cs = sorted(c for p, c in results if p == probe)
        if len(cs) > 1:
            growth = (results[(probe, cs[-1])][0] - results[(probe, cs[0])][0]) / (cs[-1] - cs[0])
            print(f"{probe}: about {growth:,.0f} bytes per local column")

    for problem in sorted(set(analysis.problems)):
        print("error:", problem)
    failed |= bool(analysis.problems)
    print("FAILED" if failed else "OK")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
