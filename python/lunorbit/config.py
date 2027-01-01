# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The field tables as data (spec 0032 section 8): what every document kind's fields are, their types, units,
defaults and limits, for the type stubs, the reference pages and forms made from them; and tables declared in Python
for kinds that are not lunorbit's, read by the same rules (section 8.4).

`tables(kind)` gives a document kind's table document (section 8.1): `root`, the name of its root type, and
`types`, each type the root reaches once by its name, with its `doc` and its `fields` in the file's order. Every
class with a field table gives its own by `Cls.table()`.

A table declared in Python::

    orbit = Table("Orbit", "An orbit.", [
        quantity("altitude", "km", "Its altitude: a circle.", above=0),
        quantity("semi_major_axis", "km", "Its semi-major axis."),
        number("eccentricity", "Its eccentricity.", default=0.0, at_least=0, below=1),
        one_of("size", [["altitude"], ["semi_major_axis", "eccentricity"]], "Its size."),
    ])
    values = read(text, orbit, "case.yaml")

`read` parses the text with lunorbit's parser (block style only), reads every field, collects every error located as
lunorbit's are ("case.yaml:4:13: config: start.altitude: unit 'kg' is a mass, expected a length (km)") and raises
`ReadError` with them all; else it gives `Values`, a mapping by key (a quantity a float in the field's own unit).
`tables(table)` gives 8.1's document of a Python table, `schema(table)` its JSON Schema.
"""

from __future__ import annotations

import dataclasses
import re
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field as _dataclass_field
from typing import Any

from ._lunorbit import Epoch, _flow_style, _kinds, _nearest, _parse, _quantity, _tables, _unit

__all__ = [
    "FREE",
    "Field",
    "Limit",
    "Located",
    "OneOf",
    "Range",
    "ReadError",
    "Table",
    "Values",
    "boolean",
    "bounds",
    "choice",
    "epoch",
    "integer",
    "kinds",
    "number",
    "one_of",
    "part",
    "quantity",
    "ratio",
    "read",
    "schema",
    "section",
    "sections",
    "tables",
    "text",
    "values",
]


def kinds() -> list[str]:
    """The document kinds whose tables are published: the scenario's documents, the runs' and the products'."""
    return _kinds()


# ---------------------------------------------------------------------------------------------------------------
# Declarations


class _Free:
    """The word `free` where a field allows it: the value is the caller's to choose (a design's unknown)."""

    _instance: _Free | None = None

    def __new__(cls) -> _Free:
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __repr__(self) -> str:
        return "FREE"

    def __reduce__(self) -> str:
        return "FREE"


FREE = _Free()


@dataclass(frozen=True)
class Range:
    """A value within a range, either end open (None): a mapping of `min` and `max` in the file."""

    min: float | None = None
    max: float | None = None


@dataclass(frozen=True)
class Limit:
    """A field's lower or upper limit, in the field's own unit; `exclusive`: the limit itself refused."""

    value: float
    exclusive: bool = False


_MISSING: Any = object()
_SCALARS = ("quantity", "number", "integer", "boolean", "text", "ratio", "choice", "epoch")
_LISTS = ("values", "sections")


@dataclass(frozen=True)
class Field:
    """One field of a table: made by `quantity`, `number`, `integer`, `boolean`, `text`, `ratio`, `choice`, `epoch`,
    `section`, `sections` and `values`."""

    key: str
    type: str
    doc: str = ""
    default: Any = _MISSING
    unit: str = ""
    units: tuple[str, ...] = ()
    choices: tuple[str, ...] = ()
    scale: str = ""
    table: Table | None = None
    item: Field | None = None
    optional: bool = False
    lower: Limit | None = None
    upper: Limit | None = None
    free: bool = False
    range: bool = False
    percent: bool = False
    form: Mapping[str, Any] = _dataclass_field(default_factory=dict)

    @property
    def has_default(self) -> bool:
        return self.default is not _MISSING

    @property
    def required(self) -> bool:
        """Whether the file must give it (where no group of a `one_of` holds it)."""
        if self.type == "section":
            if self.optional or self.table is None:
                return False
            return bool(self.table.required_keys() or self.table.one_ofs)
        if self.type in ("sections", "values", "part"):
            return not self.optional
        return not self.has_default and not self.optional


@dataclass(frozen=True)
class OneOf:
    """Exactly one group's first key present (`one_of`)."""

    name: str
    groups: tuple[tuple[str, ...], ...]
    doc: str = ""
    form: Mapping[str, Any] = _dataclass_field(default_factory=dict)


def _limits(
    at_least: float | None, above: float | None, at_most: float | None, below: float | None
) -> tuple[Limit | None, Limit | None]:
    if at_least is not None and above is not None:
        raise ValueError("a field takes at_least or above, not both")
    if at_most is not None and below is not None:
        raise ValueError("a field takes at_most or below, not both")
    lower = Limit(float(at_least)) if at_least is not None else Limit(float(above), True) if above is not None else None
    upper = Limit(float(at_most)) if at_most is not None else Limit(float(below), True) if below is not None else None
    return lower, upper


def _form(form: Mapping[str, Any] | None) -> dict[str, Any]:
    """A field's form annotations: the form's own (a label, help, a group, a condition), which the reader ignores."""
    out = dict(form or {})
    if any(not isinstance(k, str) for k in out):
        raise ValueError("form annotations are named by text")
    return out


def quantity(
    key: str,
    unit: str,
    doc: str = "",
    *,
    default: float | None | Any = _MISSING,
    at_least: float | None = None,
    above: float | None = None,
    at_most: float | None = None,
    below: float | None = None,
    units: Sequence[str] | None = None,
    free: bool = False,
    range: bool = False,  # noqa: A002: the form's name
    form: Mapping[str, Any] | None = None,
) -> Field:
    """A value with its unit ("500 km", "15 mN"), read by lunorbit's unit grammar into `unit`; the default and the limits
    in `unit`. `units`: the units a form offers (none: lunorbit's usual ones for the dimension). `free`: the word `free`
    reads as FREE; `range`: a mapping of `min` and `max` reads as a Range. A default of None: left out, None."""
    usual = tuple(units) if units else tuple(_unit(unit)["units"])
    lower, upper = _limits(at_least, above, at_most, below)
    return Field(key, "quantity", doc, default, unit=unit, units=usual, lower=lower, upper=upper, free=free,
                 range=range, form=_form(form))


def number(
    key: str,
    doc: str = "",
    *,
    default: float | None | Any = _MISSING,
    at_least: float | None = None,
    above: float | None = None,
    at_most: float | None = None,
    below: float | None = None,
    free: bool = False,
    range: bool = False,  # noqa: A002
    form: Mapping[str, Any] | None = None,
) -> Field:
    """A number without a unit ("0.1", "1e-7")."""
    lower, upper = _limits(at_least, above, at_most, below)
    return Field(key, "number", doc, default, lower=lower, upper=upper, free=free, range=range, form=_form(form))


def integer(
    key: str,
    doc: str = "",
    *,
    default: int | None | Any = _MISSING,
    at_least: int | None = None,
    at_most: int | None = None,
    form: Mapping[str, Any] | None = None,
) -> Field:
    """A whole number."""
    lower, upper = _limits(at_least, None, at_most, None)
    return Field(key, "integer", doc, default, lower=lower, upper=upper, form=_form(form))


def boolean(key: str, doc: str = "", *, default: bool | None | Any = _MISSING,
            form: Mapping[str, Any] | None = None) -> Field:
    """true or false."""
    return Field(key, "boolean", doc, default, form=_form(form))


def text(key: str, doc: str = "", *, default: str | None | Any = _MISSING,
         form: Mapping[str, Any] | None = None) -> Field:
    """Text: a name, a path, a label."""
    return Field(key, "text", doc, default, form=_form(form))


def ratio(
    key: str,
    doc: str = "",
    *,
    default: float | None | Any = _MISSING,
    at_least: float | None = None,
    above: float | None = None,
    at_most: float | None = None,
    below: float | None = None,
    percent: bool = False,
    free: bool = False,
    range: bool = False,  # noqa: A002
    form: Mapping[str, Any] | None = None,
) -> Field:
    """A share or a factor: a number, or a percentage ("80 %" is 0.8). `percent`: only a percentage with its sign,
    as where 5 and 0.05 would both read as something. The default and the limits as fractions."""
    lower, upper = _limits(at_least, above, at_most, below)
    return Field(key, "ratio", doc, default, lower=lower, upper=upper, percent=percent, free=free, range=range,
                 form=_form(form))


def choice(key: str, choices: Sequence[str], doc: str = "", *, default: str | None | Any = _MISSING,
           form: Mapping[str, Any] | None = None) -> Field:
    """One of the words given."""
    if default is not _MISSING and default is not None and default not in choices:
        raise ValueError(f"{key}: the default '{default}' is not one of {', '.join(choices)}")
    return Field(key, "choice", doc, default, choices=tuple(choices), form=_form(form))


def epoch(key: str, doc: str = "", *, scale: str = "TDB", default: str | None | Any = _MISSING,
          form: Mapping[str, Any] | None = None) -> Field:
    """An epoch in `scale` (TDB or GPS), as lunorbit's files write it: a calendar date or a day count from
    2000-01-01T00:00:00 with the scale ("2027-01-01T00:00:00 TDB", "9800.5 TDB"); read as the text."""
    if scale not in ("TDB", "GPS"):
        raise ValueError(f"{key}: an epoch's scale is TDB or GPS, not {scale}")
    return Field(key, "epoch", doc, default, scale=scale, form=_form(form))


def section(key: str, table: Table, doc: str = "", *, optional: bool = False,
            form: Mapping[str, Any] | None = None) -> Field:
    """A mapping read by `table`. Left out: None where `optional`, else the table's defaults where it has no required
    field (a missing key otherwise). A key with nothing after it reads as an empty mapping: the defaults."""
    return Field(key, "section", doc or table.doc, table=table, optional=optional, form=_form(form))


def sections(key: str, table: Table, doc: str = "", *, optional: bool = False,
             form: Mapping[str, Any] | None = None) -> Field:
    """A list of mappings, at least one, each read by `table`. Left out: [] where `optional`."""
    return Field(key, "sections", doc or table.doc, table=table, optional=optional, form=_form(form))


def values(key: str, item: Field, doc: str = "", *, optional: bool = False,
           form: Mapping[str, Any] | None = None) -> Field:
    """A list of values, at least one, each read by `item` (a scalar field: its key unused)."""
    if item.type not in _SCALARS:
        raise ValueError(f"{key}: a list's values are scalars, not {item.type}")
    return Field(key, "values", doc or item.doc, item=item, optional=optional, form=_form(form))


def bounds(key: str, item: Field, doc: str = "", *, form: Mapping[str, Any] | None = None) -> Field:
    """A range alone: a mapping of `min` and `max`, either left out where open, each read by `item` (a scalar field:
    its key unused), read as a Range; left out: None."""
    if item.type not in ("quantity", "number", "integer", "ratio"):
        raise ValueError(f"{key}: a range's ends are numbers, not {item.type}")
    return Field(key, "bounds", doc or item.doc, None, item=item, form=_form(form))


def part(key: str, table: Table, doc: str = "", *, optional: bool = False,
         form: Mapping[str, Any] | None = None) -> Field:
    """A document named by its file's path (read as the text, for the caller to open), or written in place (a mapping
    read by `table`, its `kind` line optional): a scenario's part, a sweep's design case."""
    return Field(key, "part", doc or table.doc, table=table, optional=optional, form=_form(form))


def one_of(name: str, groups: Sequence[Sequence[str]], doc: str = "", *,
           form: Mapping[str, Any] | None = None) -> OneOf:
    """Exactly one group's first key present: the ways of giving the same thing (an orbit's size by its altitude,
    its semi-major axis and eccentricity, or its perigee and apogee). The other keys of the chosen group may follow
    their first; the other groups' keys are refused. `Values.chosen(name)` is the chosen group's first key."""
    if len(groups) < 2 or any(len(g) == 0 for g in groups):
        raise ValueError(f"{name}: one_of takes two groups or more, none of them empty")
    return OneOf(name, tuple(tuple(g) for g in groups), doc, _form(form))


class Table:
    """A table declared in Python: a name (its type's, unique among the tables it reaches), a doc, its fields in the
    file's order and its `one_of` groups. `kind`: the document's `kind` at the top, checked by `read`."""

    def __init__(self, name: str, doc: str, fields: Sequence[Field | OneOf], *, kind: str | None = None) -> None:
        self.name = name
        self.doc = doc
        self.kind = kind
        self.fields: tuple[Field, ...] = tuple(f for f in fields if isinstance(f, Field))
        self.one_ofs: tuple[OneOf, ...] = tuple(f for f in fields if isinstance(f, OneOf))
        keys = [f.key for f in self.fields]
        duplicates = sorted({k for k in keys if keys.count(k) > 1})
        if duplicates:
            raise ValueError(f"{name}: keys given twice: {', '.join(duplicates)}")
        if kind is not None and "kind" in keys:
            raise ValueError(f"{name}: 'kind' is the document's kind, not a field")
        self._group: dict[str, OneOf] = {}
        for o in self.one_ofs:
            for g in o.groups:
                for k in g:
                    if k not in keys:
                        raise ValueError(f"{name}: one_of '{o.name}' names '{k}', which is not a field")
            for k in {k for g in o.groups for k in g}:
                if k in self._group and self._group[k] is not o:
                    raise ValueError(f"{name}: '{k}' is in two one_of declarations")
                self._group[k] = o
        self._by_key = {f.key: f for f in self.fields}

    def field(self, key: str) -> Field:
        return self._by_key[key]

    def keys(self) -> list[str]:
        return [f.key for f in self.fields]

    def group_of(self, key: str) -> OneOf | None:
        return self._group.get(key)

    def required_keys(self) -> list[str]:
        """The keys the file must give, outside the one_of groups."""
        return [f.key for f in self.fields if f.required and f.key not in self._group]

    def __repr__(self) -> str:
        return f"Table({self.name!r}, {len(self.fields)} fields)"


# ---------------------------------------------------------------------------------------------------------------
# Reading


@dataclass(frozen=True)
class Located:
    """One error, located as lunorbit's are: `str()` is "[file:line:column: ]component: [path: ]message"."""

    message: str
    path: str = ""
    file: str = ""
    line: int = 0
    column: int = 0
    component: str = "config"

    @property
    def source(self) -> str:
        if self.line <= 0:
            return self.file
        place = f"{self.line}:{self.column}"
        return f"{self.file}:{place}" if self.file else place

    def __str__(self) -> str:
        out = f"{self.source}: " if self.source else ""
        out += f"{self.component}: "
        if self.path:
            out += f"{self.path}: "
        return out + self.message


class ReadError(ValueError):
    """A document that cannot be read: `errors`, every error found, each `Located`; the message one a line."""

    def __init__(self, errors: Sequence[Located]) -> None:
        self.errors = list(errors)
        super().__init__("\n".join(str(e) for e in self.errors))


class Values(Mapping[str, Any]):
    """A mapping read by a table: each field's value by its key (a quantity a float in the field's unit, a section a
    `Values`, a list a list; None where left out without a default; FREE or a Range where the field allows them)."""

    def __init__(self, table: Table, path: str, file: str, line: int, column: int) -> None:
        self.table = table
        self.path = path
        self.file = file
        self._line = line
        self._column = column
        self._data: dict[str, Any] = {}
        self._at: dict[str, tuple[int, int]] = {}
        self._given: set[str] = set()
        self._chosen: dict[str, str | None] = {}

    def __getitem__(self, key: str) -> Any:
        return self._data[key]

    def __iter__(self) -> Iterator[str]:
        return iter(self._data)

    def __len__(self) -> int:
        return len(self._data)

    def __repr__(self) -> str:
        return f"Values({self.table.name}, {self._data!r})"

    def has(self, key: str) -> bool:
        """Whether the file gives the key (a default is not given)."""
        return key in self._given

    def chosen(self, name: str) -> str | None:
        """The first key of the group a `one_of` chose."""
        return self._chosen.get(name)

    def place(self, key: str | None = None) -> str:
        """The key's path in the document ("start.altitude"); the mapping's own without one."""
        return _join(self.path, key) if key else self.path

    def located(self, key: str | None, message: str) -> Located:
        line, column = self._at.get(key, (self._line, self._column)) if key else (self._line, self._column)
        return Located(message, self.place(key), self.file, line, column)

    def where(self, key: str | None = None) -> str:
        """The located prefix "file:line:column: path" of the key's value (the mapping's where it is left out)."""
        e = self.located(key, "")
        return f"{e.source}: {e.path}" if e.path else e.source

    def error(self, key: str | None, message: str) -> ReadError:
        """A ReadError located at the key, for the caller's checks across fields: `raise values.error(...)`."""
        return ReadError([self.located(key, message)])

    def as_dict(self) -> dict[str, Any]:
        """Plain data: sections as dicts, FREE as 'free', a Range as {'min', 'max'}."""
        return {k: _plain(v) for k, v in self._data.items()}


def _plain(v: Any) -> Any:
    if isinstance(v, Values):
        return v.as_dict()
    if isinstance(v, list):
        return [_plain(x) for x in v]
    if v is FREE:
        return "free"
    if isinstance(v, Range):
        return {"min": v.min, "max": v.max}
    return v


def _join(path: str, key: str) -> str:
    return f"{path}.{key}" if path else key


_NODE_NAMES = {"null": "nothing", "scalar": "a value", "map": "a mapping", "seq": "a sequence"}
_DECIMAL = re.compile(r"[-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)?")
_INTEGER = re.compile(r"[-+]?[0-9]+")


def _number_text(v: float) -> str:
    """A number as lunorbit writes it: whole numbers without a point, else the shortest that reads back."""
    if float(v).is_integer() and abs(v) < 1e15:
        return str(int(v))
    return repr(float(v))


def _did_you_mean(word: str, candidates: Sequence[str]) -> str:
    n = _nearest(word, list(candidates))
    return f"; did you mean '{n}'?" if n else ""


class _Reader:
    def __init__(self, file: str) -> None:
        self.file = file
        self.errors: list[Located] = []

    def fail(self, path: str, node: tuple, message: str) -> None:
        self.errors.append(Located(message, path, self.file, node[1], node[2]))

    # A mapping by its table.
    def table(self, node: tuple, table: Table, path: str, skip: frozenset[str] = frozenset()) -> Values | None:
        if node[0] == "null":
            node = ("map", node[1], node[2], [])
        if node[0] != "map":
            self.fail(path, node, f"expected a mapping ({table.name}), got {_NODE_NAMES[node[0]]}")
            return None
        out = Values(table, path, self.file, node[1], node[2])
        entries: dict[str, tuple] = {}
        for key, line, column, value in node[3]:
            if key in skip:
                continue
            if key in entries:
                self.fail(_join(path, key), ("", line, column), f"duplicate key '{key}'")
                continue
            if key not in table._by_key:
                self.fail(
                    _join(path, key), ("", line, column),
                    f"unknown key '{key}' (expected: {', '.join(table.keys())}){_did_you_mean(key, table.keys())}",
                )
                continue
            entries[key] = value
            out._at[key] = (value[1], value[2]) if value[0] != "null" else (line, column)
        excluded = self._one_ofs(node, table, path, entries, out)
        for f in table.fields:
            if f.key in excluded:
                out._data[f.key] = None
                continue
            value = entries.get(f.key)
            if value is not None and not (value[0] == "null" and f.type in _SCALARS + _LISTS + ("bounds", "part")):
                out._given.add(f.key)
                out._data[f.key] = self.value(value, f, _join(path, f.key))
            else:
                out._data[f.key] = self.absent(node, f, path)
        return out

    def _one_ofs(self, node: tuple, table: Table, path: str, entries: dict[str, tuple], out: Values) -> set[str]:
        """The keys of the groups not chosen (refused where given): each one_of's choice checked."""
        excluded: set[str] = set()
        for o in table.one_ofs:
            # The groups whose first key is given, in the file's order: the first one written is the choice.
            given = sorted((g for g in o.groups if g[0] in entries), key=lambda g: entries[g[0]][1:3])
            firsts = ", ".join(f"'{g[0]}'" for g in o.groups)
            what = o.doc or o.name
            if not given:
                self.fail(path, node, f"missing one of {firsts} ({what})")
                out._chosen[o.name] = None
                excluded |= {k for g in o.groups for k in g}
                continue
            chosen = given[0]
            out._chosen[o.name] = chosen[0]
            for g in given[1:]:
                self.fail(_join(path, g[0]), entries[g[0]],
                          f"give one of {firsts} ({what}): '{chosen[0]}' is given too")
            others = {k for g in o.groups for k in g} - set(chosen)
            for k in sorted(others & set(entries), key=lambda k: (entries[k][1], entries[k][2])):
                if not any(g[0] == k for g in given[1:]):
                    owner = next(g[0] for g in o.groups if k in g)
                    self.fail(_join(path, k), entries[k], f"'{k}' goes with '{owner}', not with '{chosen[0]}' ({what})")
            excluded |= others
        return excluded

    def absent(self, node: tuple, f: Field, path: str) -> Any:
        if f.type == "section":
            if f.optional:
                return None
            assert f.table is not None
            if f.required:
                self.fail(path, node, f"missing key '{f.key}'")
                return None
            return self.table(("map", node[1], node[2], []), f.table, _join(path, f.key))
        if f.type in _LISTS:
            if not f.optional:
                self.fail(path, node, f"missing key '{f.key}'")
            return []
        if f.type == "part" and f.optional:
            return None
        if f.has_default:
            return f.default
        # A key of the chosen group is required as any other; the other groups' keys never come here.
        self.fail(path, node, f"missing key '{f.key}'")
        return None

    def value(self, node: tuple, f: Field, path: str) -> Any:
        if f.type == "section":
            assert f.table is not None
            return self.table(node, f.table, path)
        if f.type == "sections":
            assert f.table is not None
            read = [self.table(item, f.table, p) for p, item in self.items(node, path, "mappings")]
            return [v for v in read if v is not None]
        if f.type == "values":
            assert f.item is not None
            return [self.scalar(item, f.item, p) for p, item in self.items(node, path, "values")]
        if f.type == "bounds":
            assert f.item is not None
            if node[0] != "map":
                self.fail(path, node, f"expected a mapping of min and max, either left out where open, got "
                          f"{_NODE_NAMES[node[0]]}")
                return None
            return self.range(node, f.item, path)
        if f.type == "part":
            return self.part(node, f, path)
        return self.scalar(node, f, path)

    def part(self, node: tuple, f: Field, path: str) -> str | Values | None:
        assert f.table is not None
        if node[0] == "scalar":
            return node[3]
        if node[0] != "map":
            self.fail(path, node, f"expected a file's path or the document in place, got {_NODE_NAMES[node[0]]}")
            return None
        kind = next((e for e in node[3] if e[0] == "kind"), None)
        if kind is not None and f.table.kind and not (kind[3][0] == "scalar" and kind[3][3] == f.table.kind):
            word = kind[3][3] if kind[3][0] == "scalar" else ""
            self.fail(_join(path, "kind"), kind[3], f"expected kind '{f.table.kind}', got '{word}'")
        return self.table(node, f.table, path, frozenset({"kind"}) if f.table.kind else frozenset())

    def items(self, node: tuple, path: str, what: str) -> list[tuple[str, tuple]]:
        if node[0] != "seq":
            self.fail(path, node, f"expected a sequence of {what}, one a line ('- ...'), got {_NODE_NAMES[node[0]]}")
            return []
        if not node[3]:
            self.fail(path, node, f"expected at least one of the {what}")
        return [(f"{path}[{k}]", item) for k, item in enumerate(node[3])]

    def scalar(self, node: tuple, f: Field, path: str) -> Any:
        if f.range and node[0] == "map":
            return self.range(node, f, path)
        if node[0] != "scalar":
            self.fail(path, node, f"expected {_what(f)}, got {_NODE_NAMES[node[0]]}")
            return None
        s: str = node[3]
        if f.free and s == "free" and not node[4]:
            return FREE
        try:
            v = self.parse(s, f)
        except ValueError as e:
            self.fail(path, node, str(e))
            return None
        if isinstance(v, int | float) and not isinstance(v, bool):
            self.check_limits(node, f, path, float(v), s)
        return v

    @staticmethod
    def parse(s: str, f: Field) -> Any:
        if f.type == "quantity":
            return _quantity(s, f.unit)
        if f.type == "ratio":
            if f.percent and not (s.endswith("%") and " " in s):
                raise ValueError(f"'{s}': a percentage with its sign ('5 %')")
            return _quantity(s, "1")
        if f.type == "number":
            if not _DECIMAL.fullmatch(s):
                raise ValueError(f"'{s}' is not a number")
            return float(s)
        if f.type == "integer":
            if not _INTEGER.fullmatch(s):
                raise ValueError(f"'{s}' is not an integer")
            return int(s)
        if f.type == "boolean":
            if s not in ("true", "false"):
                raise ValueError(f"'{s}' is not true or false")
            return s == "true"
        if f.type == "choice":
            if s not in f.choices:
                raise ValueError(f"unknown choice '{s}' (one of: {', '.join(f.choices)}){_did_you_mean(s, f.choices)}")
            return s
        if f.type == "epoch":
            if not s.endswith(f" {f.scale}"):
                raise ValueError(f"'{s}': an epoch in {f.scale} ('2027-01-01T00:00:00 {f.scale}')")
            Epoch(s)
            return s
        return s

    def check_limits(self, node: tuple, f: Field, path: str, x: float, shown: str) -> None:
        if f.lower and not (x > f.lower.value if f.lower.exclusive else x >= f.lower.value):
            word = "greater than" if f.lower.exclusive else "at least"
            self.fail(path, node, f"{shown} must be {word} {_limit_text(f.lower.value, f)}")
        if f.upper and not (x < f.upper.value if f.upper.exclusive else x <= f.upper.value):
            word = "less than" if f.upper.exclusive else "at most"
            self.fail(path, node, f"{shown} must be {word} {_limit_text(f.upper.value, f)}")

    def range(self, node: tuple, f: Field, path: str) -> Range | None:
        ends: dict[str, Any] = {}
        for key, line, column, value in node[3]:
            p = _join(path, key)
            if key not in ("min", "max"):
                hint = _did_you_mean(key, ["min", "max"])
                self.fail(p, ("", line, column), f"unknown key '{key}' (expected: min, max){hint}")
            elif key in ends:
                self.fail(p, ("", line, column), f"duplicate key '{key}'")
            elif value[0] != "null":
                ends[key] = self.scalar(value, _single(f), p)
        low, high = ends.get("min"), ends.get("max")
        if low is None and high is None:
            if "min" not in ends and "max" not in ends:
                self.fail(path, node, "a range gives its min or its max, or both")
            return None
        if low is not None and high is not None and high < low:
            self.fail(path, node, f"the max must be at least the min, {_limit_text(low, f)}")
            return None
        return Range(low, high)


def _single(f: Field) -> Field:
    """The field for one end of a range: no `free`, no `range`."""
    return Field(f.key, f.type, f.doc, unit=f.unit, units=f.units, percent=f.percent, lower=f.lower, upper=f.upper)


def _what(f: Field) -> str:
    return {
        "quantity": f"a value with its unit ({f.unit})",
        "ratio": "a percentage ('5 %')" if f.percent else "a number or a percentage",
        "number": "a number",
        "integer": "an integer",
        "boolean": "true or false",
        "choice": f"one of: {', '.join(f.choices)}",
        "epoch": f"an epoch in {f.scale}",
    }.get(f.type, "text")


def _shortest(v: float, unit: str, written: str) -> str | None:
    """`v` (in `unit`) as the shortest decimal in the unit `written` ('%' a percentage) that lunorbit reads back to the
    same bits; None where none does."""
    factor = 0.01 if written == "%" else _quantity(f"1 {written}", unit)
    x = v / factor
    for digits in range(1, 18):
        text = f"{_number_text(float(f'{x:.{digits}g}'))} {written}"
        try:
            back = _quantity(text, unit)
        except ValueError:
            continue
        if back == v:
            return text
    return None


def _limit_text(v: float, f: Field) -> str:
    if f.type == "quantity":
        return _shortest(v, f.unit, f.unit) or f"{_number_text(v)} {f.unit}"
    if f.type == "ratio" and f.percent:
        return _shortest(v, "1", "%") or _number_text(v)
    return _number_text(v)


def _source_position(source: str) -> tuple[str, int, int]:
    """'file:line:column' (the file may hold colons) as its parts; a source without a position: the file alone."""
    parts = source.rsplit(":", 2)
    if len(parts) == 3 and parts[1].isdigit() and parts[2].isdigit():
        return parts[0], int(parts[1]), int(parts[2])
    return source, 0, 0


def _tree_of(data: Any) -> tuple:
    """A document given as data (a mapping as YAML or JSON gives it) as the parser's tree, without places: each
    value as its text (a boolean true or false, a float its shortest repr)."""
    if data is None:
        return ("null", 0, 0)
    if isinstance(data, Mapping):
        return ("map", 0, 0, [(str(k), 0, 0, _tree_of(v)) for k, v in data.items()])
    if isinstance(data, list | tuple):
        return ("seq", 0, 0, [_tree_of(v) for v in data])
    if isinstance(data, bool):
        return ("scalar", 0, 0, "true" if data else "false", False)
    if isinstance(data, float):
        return ("scalar", 0, 0, repr(data), False)
    return ("scalar", 0, 0, str(data), False)


def read(document: str | Mapping[str, Any], table: Table | Mapping[str, Table], path: Any = None) -> Values:
    """A document read by a table (or by the table of its `kind`, from a mapping of kinds to tables): every error
    collected into one ReadError, located in `path` (the file's name in the messages). The document is its text, or
    its data (a mapping as YAML or JSON gives it, such as a form's), whose errors are located by their paths alone."""
    file = "" if path is None else str(path)
    reader = _Reader(file)
    if isinstance(document, str):
        tree = _parse(document, file)
        if tree[0] == "error":
            name, line, column = _source_position(tree[1])
            raise ReadError([Located(tree[3], "", name or file, line, column, tree[2])])
        for line, column in _flow_style(document, file):
            reader.errors.append(
                Located("flow style ({...} or [...]): write it in block style, one entry a line", "", file, line,
                        column)
            )
    else:
        tree = _tree_of(document)
    if tree[0] != "map":
        reader.fail("", tree, f"expected a mapping at the top, got {_NODE_NAMES[tree[0]]}")
        raise ReadError(reader.errors)
    chosen, by_kind = _kind_table(reader, tree, table)
    out = None
    if chosen is not None:
        out = reader.table(tree, chosen, "", frozenset({"kind"}) if by_kind else frozenset())
    if reader.errors or out is None:
        raise ReadError(sorted(reader.errors, key=lambda e: (e.line, e.column)))
    return out


def _kind_table(reader: _Reader, tree: tuple, table: Table | Mapping[str, Table]) -> tuple[Table | None, bool]:
    """The table that reads the document, and whether its `kind` chose it (the key is then not a field)."""
    if isinstance(table, Table) and not table.kind:
        return table, False
    entry = next((e for e in tree[3] if e[0] == "kind"), None)
    kinds_ = list(table) if isinstance(table, Mapping) else [table.kind]
    expected = "' or '".join(kinds_)
    if entry is None:
        reader.fail("", tree, f"missing key 'kind' (expected 'kind: {expected}')")
        return None, True
    node = entry[3]
    word = node[3] if node[0] == "scalar" else ""
    if word not in kinds_:
        reader.fail("kind", node, f"expected kind '{expected}', got '{word}'{_did_you_mean(word, kinds_)}")
        return None, True
    return (table[word] if isinstance(table, Mapping) else table), True


# ---------------------------------------------------------------------------------------------------------------
# The table document (section 8.1) and the JSON Schema of a Python table


def tables(kind: str | Table) -> dict[str, Any]:
    """A document kind's table document (spec 0032 section 8.1), or a Python table's: its root type and every type
    it reaches."""
    if not isinstance(kind, Table):
        return _tables(kind)
    types: dict[str, Any] = {}
    _define(kind, types, {})
    return {"root": kind.name, "types": types}


def _reached(table: Table) -> Iterator[Table]:
    for f in table.fields:
        if f.table is not None:
            yield f.table


def _define(table: Table, types: dict[str, Any], seen: dict[str, Table]) -> None:
    if table.name in seen:
        if seen[table.name] is not table:
            raise ValueError(f"two tables named '{table.name}'")
        return
    seen[table.name] = table
    entry: dict[str, Any] = {"doc": table.doc}
    if table.kind:
        entry["kind"] = table.kind
    types[table.name] = entry
    entry["fields"] = [_field_entry(f, table) for f in table.fields]
    if table.one_ofs:
        entry["one_of"] = [
            {"name": o.name, "doc": o.doc, "groups": [list(g) for g in o.groups]}
            | ({"form": dict(o.form)} if o.form else {})
            for o in table.one_ofs
        ]
    for t in _reached(table):
        _define(t, types, seen)


def _type_entry(f: Field) -> dict[str, Any]:
    if f.type == "section":
        assert f.table is not None
        return {"type": "object", "of": f.table.name}
    if f.type == "part":
        assert f.table is not None
        return {"type": "part", "of": f.table.name}
    if f.type == "bounds":
        assert f.item is not None
        return {"type": "bounds", "item": _type_entry(f.item)}
    if f.type == "sections":
        assert f.table is not None
        return {"type": "list", "of": f.table.name}
    if f.type == "values":
        assert f.item is not None
        return {"type": "list", "item": _type_entry(f.item)}
    out: dict[str, Any] = {"type": f.type}
    if f.type == "quantity":
        out |= {"unit": f.unit, "dimension": _unit(f.unit)["dimension"], "units": list(f.units)}
    elif f.type == "choice":
        out["choices"] = list(f.choices)
    elif f.type == "epoch":
        out["scale"] = f.scale
    if f.percent:
        out["percent"] = True
    if f.free:
        out["free"] = True
    if f.range:
        out["range"] = True
    for name, limit in (("lower", f.lower), ("upper", f.upper)):
        if limit is not None:
            out[name] = {"value": limit.value, "exclusive": limit.exclusive}
    return out


def _default_text(f: Field) -> Any:
    """The default as a file writes it: a quantity in the first of its usual units that writes it exactly, a
    percentage with its sign."""
    v = f.default
    if f.type == "quantity":
        for u in (*f.units, f.unit):
            text = _shortest(v, f.unit, u)
            if text is not None:
                return text
        return f"{_number_text(v)} {f.unit}"
    if f.type == "ratio" and f.percent:
        return _limit_text(v, f)
    return v


def _field_entry(f: Field, table: Table) -> dict[str, Any]:
    out: dict[str, Any] = {"key": f.key, "doc": f.doc}
    t = _type_entry(f)
    limits = {k: t.pop(k) for k in ("lower", "upper") if k in t}
    out |= t
    group = table.group_of(f.key)
    out["required"] = f.required and group is None
    if f.optional and f.type in ("section", "sections", "part"):
        out["optional"] = True  # left out: none, not the table's defaults
    if group is not None:
        out["one_of"] = group.name
    out |= limits
    if f.has_default and f.default is not None and f.type in _SCALARS:
        out["default"] = _default_text(f)
    if f.form:
        out["form"] = dict(f.form)
    return out


_QUANTITY_PATTERN = r"^[-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)? +[A-Za-z][A-Za-z0-9^*/-]*$"
_PERCENT_PATTERN = r"^[-+]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][-+]?[0-9]+)? +%$"
_EPOCH_PATTERN = (
    r"^([0-9]{4}-([0-9]{2}-[0-9]{2}|[0-9]{3})T[0-9]{2}:[0-9]{2}:[0-9]{2}(\.[0-9]{1,18})?"
    r"|[-+]?([0-9]+(\.[0-9]{0,18})?|\.[0-9]{1,18})) {scale}$"
)


def _limits_text(f: Field) -> str:
    parts = []
    if f.lower:
        parts.append(f"{'greater than' if f.lower.exclusive else 'at least'} {_limit_text(f.lower.value, f)}")
    if f.upper:
        parts.append(f"{'less than' if f.upper.exclusive else 'at most'} {_limit_text(f.upper.value, f)}")
    out = " and ".join(parts)
    return f"{out[0].upper()}{out[1:]}." if out else ""


def _bounded(s: dict[str, Any], f: Field) -> dict[str, Any]:
    if f.lower:
        s["exclusiveMinimum" if f.lower.exclusive else "minimum"] = f.lower.value
    if f.upper:
        s["exclusiveMaximum" if f.upper.exclusive else "maximum"] = f.upper.value
    return s


def _scalar_schema(f: Field) -> dict[str, Any]:
    if f.type == "quantity":
        s: dict[str, Any] = {"type": "string", "pattern": _QUANTITY_PATTERN, "examples": [f"1 {f.unit}"]}
    elif f.type == "ratio":
        percent = {"type": "string", "pattern": _PERCENT_PATTERN, "examples": ["80 %"]}
        s = percent if f.percent else {"anyOf": [_bounded({"type": "number"}, f), percent]}
    elif f.type == "number":
        s = _bounded({"type": "number"}, f)
    elif f.type == "integer":
        s = _bounded({"type": "integer"}, f)
    elif f.type == "boolean":
        s = {"type": "boolean"}
    elif f.type == "choice":
        s = {"type": "string", "enum": list(f.choices)}
    elif f.type == "epoch":
        s = {"type": "string", "pattern": _EPOCH_PATTERN.replace("{scale}", f.scale)}
    else:
        s = {"type": "string"}
    alternatives = [s]
    if f.free:
        alternatives.append({"const": "free"})
    if f.range:
        end = _scalar_schema(_single(f))
        alternatives.append({
            "type": "object",
            "properties": {"min": end, "max": end},
            "minProperties": 1,
            "additionalProperties": False,
        })
    return alternatives[0] if len(alternatives) == 1 else {"anyOf": alternatives}


def _description(f: Field) -> str:
    if f.type == "bounds" and f.item is not None:
        return _description(dataclasses.replace(f.item, doc=f.doc))
    limits = _limits_text(f)
    out = f"{f.doc} {limits}".strip() if limits else f.doc
    if f.type == "quantity":
        dimension = _unit(f.unit)["dimension"]
        out += f" Unit: {f.unit} or another unit of {dimension}." if dimension else f" Unit: {f.unit}."
    elif f.type == "ratio":
        out += " A percentage (80 %)." if f.percent else " A number, or a percentage (80 %)."
    return out.strip()


def _property(f: Field) -> dict[str, Any]:
    if f.type == "section":
        assert f.table is not None
        s: dict[str, Any] = {"anyOf": [{"$ref": f"#/$defs/{f.table.name}"}, {"type": "null"}]}
    elif f.type == "sections":
        assert f.table is not None
        s = {"type": "array", "items": {"$ref": f"#/$defs/{f.table.name}"}, "minItems": 1}
    elif f.type == "values":
        assert f.item is not None
        s = {"type": "array", "items": _scalar_schema(f.item), "minItems": 1}
    elif f.type == "bounds":
        assert f.item is not None
        end = _scalar_schema(f.item)
        s = {"type": "object", "properties": {"min": end, "max": end}, "minProperties": 1,
             "additionalProperties": False}
    elif f.type == "part":
        assert f.table is not None
        s = {"anyOf": [{"type": "string", "description": "The file's path."}, {"$ref": f"#/$defs/{f.table.name}"}]}
    else:
        s = _scalar_schema(f)
    description = _description(f)
    if description:
        s["description"] = description
    return s


def _object_schema(table: Table, top: bool) -> dict[str, Any]:
    properties: dict[str, Any] = {}
    required: list[str] = []
    if top and table.kind:
        properties["kind"] = {"const": table.kind, "description": "The document's kind."}
        required.append("kind")
    for f in table.fields:
        properties[f.key] = _property(f)
    required += table.required_keys()
    s: dict[str, Any] = {"type": "object"}
    if table.doc:
        s["description"] = table.doc
    s["properties"] = properties
    if required:
        s["required"] = required
    s["additionalProperties"] = False
    if table.one_ofs:
        s["allOf"] = [{"oneOf": [{"required": [g[0]]} for g in o.groups]} for o in table.one_ofs]
    return s


def schema(table: Table) -> dict[str, Any]:
    """A Python table's JSON Schema (draft 2020-12), for editors: the same forms as the C++ tables' schemas."""
    types: dict[str, Table] = {}

    def reach(t: Table) -> None:
        if t.name in types:
            if types[t.name] is not t:
                raise ValueError(f"two tables named '{t.name}'")
            return
        types[t.name] = t
        for u in _reached(t):
            reach(u)

    reach(table)
    out: dict[str, Any] = {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": table.kind or table.name,
    }
    out |= _object_schema(table, True)
    defs = {name: _object_schema(t, False) for name, t in types.items() if t is not table}
    if defs:
        out["$defs"] = defs
    return out
