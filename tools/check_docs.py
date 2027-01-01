#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Checks that the user guide quotes the example programs verbatim, that the documents' links lead somewhere, and that
what a user reads cites no internal document.

A code block in docs/guide/*.md, in the package's own page python/README.md or in README.md, preceded by a marker
line

    <!-- example: examples/autodiff.cpp#derivative -->

must equal the region between the two `// [derivative]` lines of that file
(`# [name]` in YAML files), after removing the common indentation. The
examples are compiled and run by ctest, so quoted code is code that builds and
runs.

A relative link in one of the repository's documents (README.md and the other pages at the top, python/*.md, the
guide, the reference, oracle/README.md) must name a file or a folder of the tree. So must a link to the
repository's own address on `main`: python/README.md is the page the package index shows, where a relative link
leads nowhere.

The design documents are internal, and the code's comments cite them by number ("spec 0004", "ADR-0028"). No such
number stands where a user reads: the documents above, the examples and the models, the JSON Schemas, the strings of
the Python package and its stubs (help() shows them), the strings of the C++ sources (messages, the module's
docstrings, the field tables' descriptions).

    tools/check_docs.py          check
    tools/check_docs.py --fix    copy the example regions into the marked blocks
"""

import ast
import pathlib
import re
import sys
import textwrap

ROOT = pathlib.Path(__file__).resolve().parent.parent
MARKER = re.compile(r"<!--\s*example:\s*(\S+)#(\S+)\s*-->")
LINK = re.compile(r"\[[^\]\n]*\]\(([^)\s]+)\)")
FENCE = re.compile(r"^```.*?^```", re.MULTILINE | re.DOTALL)
CODE = re.compile(r"`[^`\n]*`")
OWN = re.compile(r"https://github\.com/luna-space/lunorbit/(?:blob|tree)/main/")

INTERNAL = re.compile(r"\b(?:[Ss]pecs?|ADRs?)[\s-]+\d{4}\b")
# The one sentence that says what the numbers in the code's comments are (docs/guide/README.md, "Background").
SAID_ONCE = '("spec 0004", "ADR-0028")'
# C++ outside its strings: comments, character literals; and its string literals, adjacent ones one text.
CPP = re.compile(r"""//[^\n]*|/\*.*?\*/|'(?:\\.|[^'\\\n])'|"(?:\\.|[^"\\\n])*"(?:\s*"(?:\\.|[^"\\\n])*")*""", re.DOTALL)


def documents() -> list[pathlib.Path]:
    """The documents whose links are checked."""
    found = [*ROOT.glob("*.md"), *(ROOT / "python").glob("*.md"), *(ROOT / "docs").glob("*.md"),
             *(ROOT / "docs" / "guide").glob("*.md"), *(ROOT / "docs" / "reference").glob("*.md"),
             ROOT / "oracle" / "README.md"]
    # A link at the top is the private material of a working checkout (never in git).
    return sorted(doc for doc in found if doc.exists() and not doc.is_symlink())


def dead_links(doc: pathlib.Path):
    """(line number, target) of each link of the document into the tree that names nothing in it."""
    text = doc.read_text()
    # Code keeps its line breaks, so that the line numbers stay the document's.
    text = FENCE.sub(lambda m: "\n" * m.group(0).count("\n"), text)
    text = CODE.sub("", text)
    for number, line in enumerate(text.splitlines(), 1):
        for target in LINK.findall(line):
            own = OWN.match(target)
            if own:
                if not (ROOT / target[own.end():].split("#")[0]).exists():
                    yield number, target
                continue
            if re.match(r"[a-z][a-z0-9+.-]*:", target) or target.startswith("#"):
                continue
            if not (doc.parent / target.split("#")[0]).exists():
                yield number, target


def read_by_users():
    """(file, line number, text) of each text a user reads: a whole file, or one string of a source."""
    whole = [*documents(), *(ROOT / "examples").rglob("*.py"), *(ROOT / "examples").rglob("*.yaml"),
             *(ROOT / "models").rglob("*.yaml"), *(ROOT / "schema").glob("*.json"),
             *(ROOT / "python" / "lunorbit").rglob("*.pyi")]
    for path in sorted(whole):
        yield path, 1, path.read_text()
    for path in sorted((ROOT / "python" / "lunorbit").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                yield path, node.lineno, node.value
    for top in ("src", "apps", "python/src"):
        for path in sorted((ROOT / top).rglob("*.[ch]pp")):
            if "tests" in path.parts:
                continue
            text = path.read_text()
            for m in CPP.finditer(text):
                if m.group(0).startswith('"'):
                    joined = re.sub(r'"\s*"', "", m.group(0)) if "\n" in m.group(0) else m.group(0)
                    yield path, text.count("\n", 0, m.start()) + 1, joined


def internal_references():
    """(file, line number, reference) of each internal document cited where a user reads."""
    for path, first, text in read_by_users():
        for m in INTERNAL.finditer(text.replace(SAID_ONCE, " " * len(SAID_ONCE))):
            yield path, first + text.count("\n", 0, m.start()), " ".join(m.group(0).split())


def region(path: pathlib.Path, name: str):
    lines = path.read_text().splitlines()
    tags = {f"// [{name}]", f"# [{name}]"}
    idx = [i for i, line in enumerate(lines) if line.strip() in tags]
    if len(idx) != 2:
        return None
    return textwrap.dedent("\n".join(lines[idx[0] + 1 : idx[1]])).strip("\n")


def blocks(doc: pathlib.Path):
    """(marker line number, file, region, code block, (first, end) line indices of the code) per marked block."""
    lines = doc.read_text().splitlines()
    i = 0
    while i < len(lines):
        m = MARKER.search(lines[i])
        if m:
            start = i + 1
            while start < len(lines) and not lines[start].startswith("```"):
                start += 1
            end = start + 1
            while end < len(lines) and not lines[end].startswith("```"):
                end += 1
            yield i + 1, m.group(1), m.group(2), "\n".join(lines[start + 1 : end]).strip("\n"), (start + 1, end)
            i = end
        i += 1


def main() -> int:
    fix = "--fix" in sys.argv[1:]
    issues = 0
    checked = 0
    for doc in [*sorted((ROOT / "docs" / "guide").glob("*.md")), ROOT / "python" / "README.md", ROOT / "README.md"]:
        replacements = []
        for line, file, name, code, span in blocks(doc):
            checked += 1
            where = f"{doc.relative_to(ROOT)}:{line}"
            source = ROOT / file
            if not source.exists():
                print(f"{where}: {file} does not exist")
                issues += 1
                continue
            expected = region(source, name)
            if expected is None:
                print(f"{where}: no region '// [{name}]' (exactly two marker lines) in {file}")
                issues += 1
            elif textwrap.dedent(code).strip("\n") != expected:
                if fix:
                    replacements.append((span, expected))
                    print(f"{where}: updated from {file}#{name}")
                else:
                    print(f"{where}: code block differs from {file}#{name}")
                    issues += 1
        if replacements:
            lines = doc.read_text().splitlines()
            for ( first, end ), code in reversed(replacements):
                lines[first:end] = code.splitlines()
            doc.write_text("\n".join(lines) + "\n")
    for doc in documents():
        for line, target in dead_links(doc):
            print(f"{doc.relative_to(ROOT)}:{line}: the link to {target} leads nowhere")
            issues += 1
    for path, line, reference in internal_references():
        print(f"{path.relative_to(ROOT)}:{line}: cites {reference}, an internal document")
        issues += 1
    print(f"docs: {checked} quoted block(s), {len(documents())} document(s)' links, {issues} issue(s)")
    return 1 if issues else 0


if __name__ == "__main__":
    sys.exit(main())
