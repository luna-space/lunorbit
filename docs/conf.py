# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The documentation site (Read the Docs; locally `bash tools/check.sh site`): Sphinx on the repository's own Markdown
(MyST), the Furo theme. The pages are the files as GitHub shows them; three things are done in the build alone:

- a line `<!-- include: PATH -->` is replaced by that file (the README on the front page, the CHANGELOG);
- a link to a file of the repository that is no page of the site (an example, the licence, a header) goes to that file
  on GitHub, and a link to a page is made relative to the page that holds it (an included file's links were written
  from its own directory);
- a line `<!-- api: lunorbit.orbits: elements state -->` (docs/api/) is replaced by those names' entries, made from
  their docstrings. A build fails where a public name is on no page.

The package is imported from python/ without its compiled engine: the native modules' type stubs, which hold their
signatures and docstrings, are loaded in their place, and numpy is stubbed (autodoc's mock)."""

import __future__

import importlib
import importlib.abc
import importlib.machinery
import importlib.util
import inspect
import os
import pathlib
import re
import sys

from sphinx.errors import ExtensionError
from sphinx.ext.autodoc.mock import mock

DOCS = pathlib.Path(__file__).resolve().parent
ROOT = DOCS.parent
GITHUB = "https://github.com/luna-space/lunorbit"


def _version() -> str:
    text = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    return re.search(r"VERSION\s+(\d+\.\d+\.\d+)", text).group(1)


project = "lunorbit"
author = "Luna Space Ltd."
copyright = "2026, 2027, Luna Space Ltd."  # noqa: A001 (Sphinx's name)
release = _version()
version = release

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.mathjax",
]
source_suffix = {".md": "markdown"}
root_doc = "index"
# A folder linked into a working checkout is not this repository's, and never part of the site.
exclude_patterns = ["_build", *(path.name for path in DOCS.iterdir() if path.is_symlink())]

myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 3
highlight_language = "none"

autodoc_member_order = "bysource"
autodoc_typehints = "signature"
autodoc_preserve_defaults = True
add_module_names = False
toc_object_entries_show_parents = "hide"
python_use_unqualified_type_names = True
python_maximum_signature_line_length = 100
suppress_warnings = ["ref.python"]  # a name of two modules (Trajectory: the document's and the model's)
default_role = "literal"  # `x` in a docstring is code

html_theme = "furo"
html_static_path = ["_static"]
html_css_files = ["site.css"]
html_title = f"lunorbit {release}"
html_theme_options = {
    "source_repository": f"{GITHUB}/",
    "source_branch": "main",
    "source_directory": "docs/",
}

# ---------------------------------------------------------------------------------------------------------------------
# The package without its engine


class _Stub(importlib.machinery.SourceFileLoader):
    """A native module from its type stub. Annotations stay text, and name what is public by its public name."""

    def get_data(self, path):
        data = super().get_data(path)
        return _public(data.decode("utf-8")).encode("utf-8") if path.endswith(".pyi") else data

    def source_to_code(self, data, path, *, _optimize=-1):
        flags = __future__.annotations.compiler_flag
        return compile(data, path, "exec", flags=flags, dont_inherit=True, optimize=_optimize)

    def set_data(self, *args, **kwargs):
        pass  # no bytecode beside the stubs

    def exec_module(self, module):
        super().exec_module(module)
        if module.__name__ == "lunorbit._lunorbit":  # values the stubs leave out
            module.__version__, module.cuda = release, True


class _Stubs(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        if name != "lunorbit._lunorbit" and not name.startswith("lunorbit._lunorbit."):
            return None
        base = ROOT.joinpath("python", *name.split("."))
        package = base / "__init__.pyi"
        file = package if package.exists() else base.with_suffix(".pyi")
        if not file.exists():
            return None
        return importlib.util.spec_from_file_location(
            name, file, loader=_Stub(name, str(file)), submodule_search_locations=[str(base)] if base.is_dir() else None
        )


def _public(stub: str) -> str:
    """A stub's text with the types in its signatures as a reader writes them: lunorbit.od.Settings for
    lunorbit._lunorbit._od.Settings, NDArray without its shape's annotation, Sequence without its module."""
    out = []
    for line in stub.split("\n"):
        if not line.startswith(("import ", "from ", "    _", "    model", "    trajectory", "    universe")):
            line = re.sub(r"Annotated\[NDArray\[numpy\.\w+\], dict\((?:[^()]|\([^()]*\))*\)\]", "NDArray", line)
            line = re.sub(r"\blunorbit\._lunorbit\._?(\w+)\.(?=[A-Z])", r"lunorbit.\1.", line)
            line = line.replace("lunorbit._lunorbit.Epoch", "lunorbit.Epoch")
            line = line.replace("collections.abc.", "").replace("numpy.typing.", "")
            line = re.sub(r"\b(?:os\.PathLike|pathlib\.Path) \| str|str \| os\.PathLike", "str | PathLike", line)
        out.append(line)
    return "\n".join(out)


sys.dont_write_bytecode = True
sys.meta_path.insert(0, _Stubs())
sys.path.insert(0, str(ROOT / "python"))
autodoc_mock_imports = ["numpy"]


def _inventory() -> set[tuple[str, str]]:
    """(module, name) of each public name: python/public_api.yaml, two levels of plain `key: value` lines."""
    names, module = set(), None
    for line in (ROOT / "python" / "public_api.yaml").read_text(encoding="utf-8").splitlines():
        if m := re.match(r"^(lunorbit[\w.]*):$", line):
            module = m.group(1)
        elif (m := re.match(r"^  (\w+): (\w+)$", line)) and m.group(2) != "leaves":
            names.add((module, m.group(1)))
    return names


with mock(autodoc_mock_imports):
    _MODULES = {module: importlib.import_module(module) for module in sorted({m for m, _ in _inventory()})}

# ---------------------------------------------------------------------------------------------------------------------
# The Python pages

_API = re.compile(r"^<!-- api: (lunorbit(?:\.\w+)?)(?:: ([^>]*?))? -->$", re.MULTILINE)


def _shown() -> set[tuple[str, str]]:
    """(module, name) of every name that a marker on a page of docs/api/ names."""
    markers = (m for page in (DOCS / "api").glob("*.md") for m in _API.finditer(page.read_text(encoding="utf-8")))
    return {(m.group(1), name) for m in markers for name in (m.group(2) or "").split()}


def _missing() -> list[str]:
    """The public names without an entry, neither there nor under the other module that shows the same object."""
    shown = _shown()
    there = {(name, id(getattr(_MODULES[module], name))) for module, name in shown}
    return sorted(
        f"{module}.{name}"
        for module, name in _inventory() - shown
        if (name, id(getattr(_MODULES[module], name))) not in there
    )


if _missing():
    raise ExtensionError("public names on no page of docs/api/: " + ", ".join(_missing()))


def _api(m: re.Match) -> str:
    """The entries of a marker's names (of the module's docstring, for a marker without names)."""
    module, names = m.group(1), m.group(2)
    if names is None:
        return f"```{{eval-rst}}\n.. automodule:: {module}\n   :no-index:\n```"
    lines = ["```{eval-rst}"]
    for name in names.split():
        thing = getattr(_MODULES[module], name)
        if inspect.isclass(thing):
            kind = "exception" if issubclass(thing, BaseException) else "class"
            options = ["   :members:"]
        elif inspect.isroutine(thing):
            kind, options = "function", []
        else:
            kind, options = "data", ["   :no-value:"]
        lines += [f".. auto{kind}:: {module}.{name}", *options, ""]
    return "\n".join([*lines, "```"])


def _literal(code: str) -> str:
    return f"``{code}``"


def _escaped(text: str) -> str:
    """Plain text as reStructuredText: `code` spans literal, the rest's markup characters escaped."""
    parts = re.split(r"(`[^`]+`)", text)
    for i, part in enumerate(parts):
        if i % 2:
            code = part[1:-1].strip()
            parts[i] = _literal(code) + ("\\ " if parts[i + 1][:1].isalnum() else "")
        else:
            part = part.replace("\\", "\\\\").replace("*", r"\*").replace("|", r"\|").replace("`", r"\`")
            parts[i] = re.sub(r"_(?=\W|$)", r"\_", part)
    return "".join(parts)


def _docstring(app, what, name, obj, options, lines: list) -> None:
    """A docstring written as plain text for help(), as reStructuredText. Between blank lines: a group indented as a
    whole is code; lines that start with "- " are a list; a line with its indented continuation is an entry, and a group
    that has one a list of entries; anything else is a paragraph."""
    groups, group = [], []
    for line in [*lines, ""]:
        if line.strip():
            group.append(line.rstrip())
        elif group:
            groups.append(group)
            group = []
    out = []
    code = False
    for group in groups:
        if all(line.startswith("    ") for line in group):
            if code:  # a blank line within it
                out += [*group, ""]
            else:
                out += [".. code-block:: python", "", *group, ""]
            code = True
            continue
        code = False
        entries, bulleted = [], any(line.startswith("- ") for line in group)
        for line in group:
            starts = line.startswith("- ") if bulleted else not line.startswith(" ")
            if starts or not entries:
                entries.append([line.removeprefix("- ").strip()])
            else:
                entries[-1].append(line.strip())
        if bulleted and not group[0].startswith("- "):  # a sentence, then its list
            out += [_escaped(" ".join(entries.pop(0))), ""]
        if bulleted or any(len(entry) > 1 for entry in entries):
            out += [f"- {_escaped(' '.join(entry))}" for entry in entries] + [""]
        else:
            out += [_escaped(" ".join(line.strip() for line in group)), ""]
    lines[:] = out


# ---------------------------------------------------------------------------------------------------------------------
# The links and the included files

_PAGES = {"README.md": "index.md", "CHANGELOG.md": "project/changelog.md", "CONTRIBUTING.md": "project/contributing.md"}
_INDICES = ("api/README", "methods/README", "reference/README")
_LINK = re.compile(r"(\]\()([^)\s]+)(\))")
_INCLUDE = re.compile(r"^<!-- include: (\S+) -->$", re.MULTILINE)
_FENCE = re.compile(r"^\s*(```|~~~)")
_OWN = re.compile(re.escape(GITHUB) + r"/(?:blob|tree)/main/")


def _target(target: str, written_from: pathlib.Path, page_dir: pathlib.Path) -> str:
    """A link's target written from the directory `written_from`, for the page in `page_dir`."""
    if own := _OWN.match(target):  # the repository's own address, in a page that a package index shows too
        target, written_from = target[own.end() :], ROOT
    elif re.match(r"^[a-z][a-z0-9+.-]*:", target) or target.startswith("#"):
        return target
    path, hash_, anchor = target.partition("#")
    resolved = (written_from / path).resolve()
    if not resolved.exists():
        return target  # not a file: code that looks like a link, or a link the build will report
    relative = resolved.relative_to(ROOT)
    if relative.as_posix() in _PAGES:  # a file at the root whose page includes it
        resolved = DOCS / _PAGES[relative.as_posix()]
        relative = resolved.relative_to(ROOT)
    if relative.parts[:1] == ("docs",) and resolved.suffix == ".md" and "internal" not in relative.parts:
        return os.path.relpath(resolved, page_dir) + hash_ + anchor
    kind = "tree" if resolved.is_dir() else "blob"
    return f"{GITHUB}/{kind}/main/{relative.as_posix()}" + hash_ + anchor


def _links(text: str, written_from: pathlib.Path, page_dir: pathlib.Path) -> str:
    """The text's Markdown links rewritten (_target), outside fenced code."""
    out, fenced = [], False
    for line in text.splitlines(keepends=True):
        if _FENCE.match(line):
            fenced = not fenced
        elif not fenced:
            line = _LINK.sub(lambda m: m.group(1) + _target(m.group(2), written_from, page_dir) + m.group(3), line)
        out.append(line)
    return "".join(out)


def _source_read(app, docname: str, source: list) -> None:
    page_dir = (DOCS / docname).parent

    def include(m):
        path = (page_dir / m.group(1)).resolve()
        return _links(path.read_text(encoding="utf-8"), path.parent, page_dir)

    # The page's own links first: an included file's were rewritten from its own directory.
    text = _INCLUDE.sub(include, _links(source[0], page_dir, page_dir))
    source[0] = _API.sub(_api, text)
    if docname in _INDICES:  # the folder's other pages, in the side bar below this one
        pages = list(dict.fromkeys(re.findall(r"\]\(([\w-]+)\.md\)", source[0])))  # in the order it links them
        source[0] += "\n```{toctree}\n:hidden:\n\n" + "\n".join(pages) + "\n```\n"


def _signature(app, what, name, obj, options, signature, returns):
    """A dataclass's default made by a factory, as Python writes one left out."""
    return (signature.replace("<factory>", "..."), returns) if signature else None


def setup(app):
    app.connect("source-read", _source_read)
    app.connect("autodoc-process-docstring", _docstring)
    app.connect("autodoc-process-signature", _signature)
