# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The reference pages (spec 0032 section 8.3): one page per document kind, docs/reference/<kind>.md, made from lunorbit's
field tables (`lunorbit.config.tables`). Run against a build's module after changing a table, then commit the pages;
python/tests/test_reference.py checks they are current.

    PYTHONPATH=build/gate/python .venv-python/bin/python tools/gen_reference.py
"""

from __future__ import annotations

import pathlib
import sys
from typing import Any

import lunorbit

TITLES = {
    "universe": "The universe",
    "trajectory": "The trajectory",
    "problem": "The problem",
    "scenario": "The scenario",
    "model": "The model",
    "run": "The orbit determination run",
    "plan": "The manoeuvre plan",
    "passes": "The ground station passes",
    "events": "The orbit events",
    "tle": "The TLE fit",
    "ephemeris": "The ephemeris conversion",
}


def anchor(name: str) -> str:
    return name.lower()


def link(name: str, types: dict[str, Any]) -> str:
    return f"[{name}](#{anchor(name)})" if name in types else f"`{name}`"


def type_text(f: dict[str, Any], types: dict[str, Any]) -> str:
    """A field's or an item's type in words, its types linked."""
    t = f["type"]
    if t == "number":
        return "number"
    if t == "integer":
        return "integer"
    if t == "boolean":
        return "true or false"
    if t == "text":
        return "text"
    if t == "path":
        return "path"
    if t == "value":
        return "value"
    if t == "quantity":
        return "quantity"
    if t == "ratio":
        return "number or percentage"
    if t == "choice":
        return "one of " + ", ".join(f"`{c}`" for c in f["choices"])
    if t == "epoch":
        return f"epoch ({f['scale']})"
    if t == "adjustable":
        return "adjustable " + type_text(f["value"], types)
    if t == "line":
        return f"{f['what']}: its line or {link(f['of'], types)}"
    if t == "reference":
        return f"name of a {link(f['of'], types)}"
    if t == "object":
        return link(f["of"], types)
    if t == "variant":
        alternatives = []
        for a in f["alternatives"]:
            alone = ", or the type alone" if a["alone"] else ""
            alternatives.append(f"`{a['tag']}` ({link(a['of'], types)}{alone})")
        return "one of " + ", ".join(alternatives)
    if t in ("list", "named_list"):
        item = link(f["of"], types) if "of" in f else type_text(f["item"], types)
        return f"list of {item}" + (", each by its name" if t == "named_list" else "")
    if t == "keyed_list":
        return f"mapping from names to {type_text(f['item'], types)}"
    if t == "vector":
        return f"{f['rows']} numbers"
    if t == "matrix":
        return f"{f['rows']} rows of {f['columns']} numbers"
    if t == "part":
        return f"path of its file, or {link(f['of'], types)} in place"
    raise ValueError(f"no words for the type {t!r}")


def unit_text(f: dict[str, Any]) -> str:
    for g in (f, f.get("value") or {}, f.get("item") or {}):
        if "units" in g:
            return ", ".join(g["units"])
    return ""


def scalar_text(v: Any) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, list):
        return "[" + ", ".join(scalar_text(x) for x in v) + "]"
    if isinstance(v, dict):
        return ", ".join(f"{k}: {scalar_text(x)}" for k, x in v.items())
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v)


def default_text(f: dict[str, Any]) -> str:
    if f["required"]:
        return "required"
    if "default" in f:
        return f"`{scalar_text(f['default'])}`"
    if f.get("absent") == "nan":
        return "free"
    return ""


def internal_unit(f: dict[str, Any]) -> str:
    for g in (f, f.get("value") or {}, f.get("item") or {}):
        if "unit" in g:
            return " " + g["unit"]
    return ""


def limits_text(f: dict[str, Any]) -> str:
    unit = internal_unit(f)
    lower, upper = f.get("lower"), f.get("upper")
    parts = []
    if lower is not None:
        parts.append(("> " if lower["exclusive"] else "≥ ") + scalar_text(lower["value"]) + unit)
    if upper is not None:
        parts.append(("< " if upper["exclusive"] else "≤ ") + scalar_text(upper["value"]) + unit)
    return ", ".join(parts)


def cell(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def page(kind: str) -> str:
    d = lunorbit.config.tables(kind)
    types = d["types"]
    lines = [
        f"# {TITLES.get(kind, kind)}: `kind: {kind}`",
        "",
        "<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->",
        "",
        "A quantity is written with its unit (`500 km`, `15 mN`), in any unit of its dimension; the units column "
        "lists the usual ones. An adjustable value is `[~|=] VALUE [in (MIN, MAX)] [| SCALE]` (spec 0032 section "
        "1.2). Limits are in the internal unit. The document's root type comes first.",
    ]
    for name, t in types.items():
        lines += ["", f"## {name}", "", cell(t["doc"])]
        notes = []
        if "kind" in t:
            notes.append(f"A document: `kind: {t['kind']}`.")
        if "key" in t:
            notes.append(f"An entry of a list by name: `{t['key']}` is its name.")
        if "tag" in t:
            notes.append(f"An alternative: `type: {t['tag']}`.")
        if notes:
            lines += ["", " ".join(notes)]
        if not t["fields"]:
            lines += ["", "No fields."]
            continue
        lines += [
            "",
            "| Key | Type | Units | Default | Limits | Description |",
            "|---|---|---|---|---|---|",
        ]
        for f in t["fields"]:
            lines.append(
                "| " + " | ".join(
                    cell(x)
                    for x in (
                        f"`{f['key']}`",
                        type_text(f, types),
                        unit_text(f),
                        default_text(f),
                        limits_text(f),
                        f["doc"],
                    )
                ) + " |"
            )
    return "\n".join(lines) + "\n"


def index() -> str:
    lines = [
        "# Reference: the documents' fields",
        "",
        "<!-- Made by tools/gen_reference.py from lunorbit's field tables (spec 0032 section 8.3); do not edit. -->",
        "",
        "Each page lists a document kind's types and their fields, as the reader takes them. The same tables give "
        "the JSON Schemas in `schema/` and Python's `lunorbit.config.tables( kind )`.",
        "",
    ]
    for kind in lunorbit.config.kinds():
        lines.append(f"- [{TITLES.get(kind, kind)}]({kind}.md): `kind: {kind}`")
    return "\n".join(lines) + "\n"


def pages() -> dict[str, str]:
    """Every page by its file's name."""
    out = {f"{kind}.md": page(kind) for kind in lunorbit.config.kinds()}
    out["README.md"] = index()
    return out


def main() -> int:
    directory = pathlib.Path(__file__).resolve().parent.parent / "docs" / "reference"
    directory.mkdir(exist_ok=True)
    for name, text in pages().items():
        (directory / name).write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
