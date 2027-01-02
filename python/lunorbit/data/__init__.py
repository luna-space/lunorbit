# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The public data files a universe names, fetched from their publishers.

A universe's document names its files: ephemerides, constants, the Earth's orientation, a gravity field. This module
knows where the public ones are published and puts them into a directory of your choice:

    from lunorbit import data

    data.fetch( "data" )                                # the set "earth": about 40 MB
    data.fetch( "data", sets=( "earth", "moon" ) )      # and the Moon's orientation and gravity field
    data.missing( "data" )                              # [] once they are there

or from the command line, `lunorbit-data fetch data`. `FILES` is the catalogue (each file's name, where it comes from,
its checksum, what it is and whose) and `SETS` the sets' names. Nothing is read from the environment and no directory
is a default: a universe names its files relative to itself, and this module only puts them where you say.

A file with a checksum is fetched once and checked: a download that differs is refused and nothing is replaced. A
file its publisher updates (the Earth orientation parameters, the space weather) has none, and is fetched again when
it is older than `max_age`. Where a publisher does not answer, the file's other addresses are tried (the IERS's tables
have two, the Earth orientation parameters too), and the other files are fetched all the same: the error at the end
names what is missing. The files stay their publishers': the wheel carries none of them. (The package's own folder
holds one file that is the wheel's, the seed of JPL's periodic orbits that `lunorbit.three_body` reads.)
"""

from __future__ import annotations

import dataclasses
import hashlib
import pathlib
import shutil
import time as _clock
import urllib.request
from collections.abc import Callable, Iterable

from .._lunorbit import Error
from ..time import DAY

__all__ = ["FILES", "SETS", "DataFile", "fetch", "missing"]


@dataclasses.dataclass(frozen=True)
class DataFile:
    """A file of the catalogue: its `name` in the directory, the `url` it is published at, its `sha256` (None for a
    file its publisher updates), the `sets` it belongs to, `about` (what it is and whose), `first_bytes` (None, or how
    many of the URL's first bytes are the file), and `also`, the other addresses the same file is published at, tried
    in turn where the first does not give it."""

    name: str
    url: str
    sha256: str | None
    sets: tuple[str, ...]
    about: str
    first_bytes: int | None = None
    also: tuple[str, ...] = ()


_NAIF = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels"
_IERS = "https://iers-conventions.obspm.fr/content/chapter5/additional_info"
# The same tables, byte for byte, in Orekit's source (a tagged release's, which does not change).
_OREKIT = (
    "https://raw.githubusercontent.com/CS-SI/Orekit/13.1/src/main/resources/assets/org/orekit/IERS-conventions/2010"
)
# ICGEM's file, byte for byte, as the Internet Archive kept it from there.
_ARCHIVE = (
    "https://web.archive.org/web/20200704232329id_/http://icgem.gfz-potsdam.de/getmodel/gfc/"
    "fc51e0803271a9355bd55be4eea2790049c50a2e0a96a2077503da1df7db3bd0"
)

#: The sets' names: what the Earth's universes of the guide name, what the Moon's add, the space weather of the
#: NRLMSISE-00 atmosphere, and DE432s.
SETS = ("earth", "moon", "space_weather", "de432s")

#: The catalogue.
FILES = (
    DataFile(
        "de440s.bsp",
        f"{_NAIF}/spk/planets/de440s.bsp",
        "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2",
        ("earth",),
        "JPL's planetary and lunar ephemerides DE440, 1849 to 2150 (NAIF; 32.7 MB)",
    ),
    DataFile(
        "gm_de440.tpc",
        f"{_NAIF}/pck/gm_de440.tpc",
        "924ddf4fb9ead9fe8a1aa55780bcabde40b09d00065d58226e24b68d8092f140",
        ("earth",),
        "DE440's gravitational parameters (NAIF; 12 kB)",
    ),
    DataFile(
        "pck00011.tpc",
        f"{_NAIF}/pck/pck00011.tpc",
        "3dff7b1dbeceaa01f25467767d3fa25816051c85d162d1edf04acb310ee28bb1",
        ("earth",),
        "The IAU's orientation models and the bodies' radii, NAIF's generic text kernel (131 kB)",
    ),
    DataFile(
        "tab5.2a.txt",
        f"{_IERS}/tab5.2a.txt",
        "19549252df9eb77c8237dbf5b749de82b7fd7713a8b60b35371538cd36b6aa1d",
        ("earth",),
        "IERS Conventions 2010, the celestial pole's X by the IAU 2006/2000A series (IERS; 150 kB)",
        also=(f"{_OREKIT}/tab5.2a.txt",),
    ),
    DataFile(
        "tab5.2b.txt",
        f"{_IERS}/tab5.2b.txt",
        "1f17a3a6ad0b468705b3323bfe72d0320ce996798ec7cba0cdde4405d88f14d9",
        ("earth",),
        "IERS Conventions 2010, the celestial pole's Y (IERS; 100 kB)",
        also=(f"{_OREKIT}/tab5.2b.txt",),
    ),
    DataFile(
        "tab5.2d.txt",
        f"{_IERS}/tab5.2d.txt",
        "fe94c83e1ef6f92b15b3f007779ae70c0984c06ee45d5511b4c821ee9a0ecded",
        ("earth",),
        "IERS Conventions 2010, the locator s + XY/2 (IERS; 10 kB)",
        also=(f"{_OREKIT}/tab5.2d.txt",),
    ),
    DataFile(
        "finals2000A.all",
        "https://datacenter.iers.org/data/9/finals2000A.all",
        None,
        ("earth",),
        "The Earth orientation parameters since 1973 with a year's predictions, updated daily (IERS; 3.4 MB)",
        also=("https://maia.usno.navy.mil/ser7/finals2000A.all",),  # the US Naval Observatory, which computes them
    ),
    DataFile(
        "EIGEN-5C.gfc",
        "https://icgem.gfz.de/getmodel/gfc/"
        "fc51e0803271a9355bd55be4eea2790049c50a2e0a96a2077503da1df7db3bd0/EIGEN-5C.gfc",
        "a32fb2d9a87500543f67b7965218e6e834f21b7e12c26875f57d909fa3861659",
        ("earth",),
        "The Earth's gravity field EIGEN-5C to degree 360 (GFZ and GRGS, from ICGEM; 4.8 MB)",
        also=(f"{_ARCHIVE}/EIGEN-5C.gfc",),
    ),
    DataFile(
        "moon_pa_de440_200625.bpc",
        f"{_NAIF}/pck/moon_pa_de440_200625.bpc",
        "60cd55aa401ea2ea97360636f567554bfe4e37bb829f901b4460a455dfaf783f",
        ("moon",),
        "The Moon's orientation, DE440's principal axes (NAIF; 12.9 MB)",
    ),
    DataFile(
        "moon_de440_250416.tf",
        f"{_NAIF}/fk/satellites/moon_de440_250416.tf",
        "a47c71e9c9f33796bdafb2c9d69a7ee447b6016ecad80f71cd6f3e479f9cf768",
        ("moon",),
        "The Moon's frames, NAIF's frame kernel (19 kB)",
    ),
    DataFile(
        "gl1800f_200_sha.tab",
        "https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/jggrx_1800f_sha.tab",
        "ff8fc2dd17ed2863862dda21b17542b399e8bb1af7ae0abaccfbb7ed45edefdb",
        ("moon",),
        "The Moon's gravity field GL1800F to degree 200 of its 1800: the table's first records (JPL, from the PDS;"
        " 2.5 MB of 198)",
        first_bytes=2476844,
    ),
    DataFile(
        "SW-All.csv",
        "https://celestrak.org/SpaceData/SW-All.csv",
        None,
        ("space_weather",),
        "The space weather since 1957 with predictions, updated several times a day (CelesTrak; 3.5 MB)",
    ),
    DataFile(
        "de432s.bsp",
        f"{_NAIF}/spk/planets/de432s.bsp",
        "363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b",
        ("de432s",),
        "JPL's planetary and lunar ephemerides DE432, 1950 to 2050 (NAIF; 10.9 MB)",
    ),
)


def _chosen(sets: str | Iterable[str], names: str | Iterable[str]) -> list[DataFile]:
    """The catalogue's files of the sets and the named ones, in the catalogue's order; one name alone is that one."""
    sets = (sets,) if isinstance(sets, str) else tuple(sets)
    names = (names,) if isinstance(names, str) else tuple(names)
    unknown = [s for s in sets if s not in SETS]
    if unknown:
        raise ValueError(f"no set {', '.join(unknown)}: the sets are {', '.join(SETS)}")
    known = {f.name for f in FILES}
    unknown = [n for n in names if n not in known]
    if unknown:
        raise ValueError(f"no file {', '.join(unknown)} in the catalogue: it has {', '.join(sorted(known))}")
    return [f for f in FILES if f.name in names or any(s in f.sets for s in sets)]


def _sha256(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _there(file: DataFile, path: pathlib.Path, max_age: float | None) -> bool:
    """Whether the file is at the path as the catalogue has it: with its checksum, or, without one, not empty and
    (with a `max_age`) no older than that."""
    if not path.is_file():
        return False
    if file.sha256 is not None:
        return _sha256(path) == file.sha256
    if path.stat().st_size == 0:
        return False
    return max_age is None or _clock.time() - path.stat().st_mtime <= max_age


def _download(url: str, target: pathlib.Path, first_bytes: int | None) -> None:
    """The URL's content, or its first bytes alone, written to the target."""
    if not url.startswith("https://"):
        raise Error(f"{url}: https alone")
    headers = {"User-Agent": "python-urllib"}
    if first_bytes is not None:
        headers["Range"] = f"bytes=0-{first_bytes - 1}"
    request = urllib.request.Request(url, headers=headers)  # noqa: S310  (https, checked above)
    with urllib.request.urlopen(request, timeout=60) as response, target.open("wb") as out:  # noqa: S310
        if first_bytes is None:
            shutil.copyfileobj(response, out)
        else:
            out.write(response.read(first_bytes))  # a server may ignore the range and send the whole


def _fetch_one(file: DataFile, path: pathlib.Path) -> None:
    """The file put at the path from the first of its addresses that gives it; an Error that says what each gave."""
    part = path.with_name(path.name + ".part")
    wrong = []
    try:
        for url in (file.url, *file.also):
            try:
                _download(url, part, file.first_bytes)
            except OSError as e:
                wrong.append(f"not fetched from {url}: {e}")
                continue
            if part.stat().st_size == 0:
                wrong.append(f"{url} gave nothing")
            elif file.sha256 is not None and _sha256(part) != file.sha256:
                wrong.append(
                    f"what {url} gave does not have the catalogue's checksum: not kept (the file changed at its"
                    " publisher, or the download was cut)"
                )
            else:
                part.replace(path)
                return
    finally:
        part.unlink(missing_ok=True)
    raise Error(f"{file.name}: {'; '.join(wrong)}")


def fetch(
    directory,
    sets: str | Iterable[str] = ("earth",),
    *,
    names: str | Iterable[str] = (),
    max_age: float = 7 * DAY,
    progress: Callable[[DataFile, str], None] | None = None,
) -> list[pathlib.Path]:
    """Puts the files of the `sets` and the named ones into `directory` (made if it is not there) and returns their
    paths, in the catalogue's order.

    A file there with its checksum is left. One without a checksum (its publisher updates it) is fetched again when
    it is older than `max_age` seconds. A download goes beside its place (`NAME.part`) and is moved in once whole and,
    where the catalogue has a checksum, equal to it. A file that none of its addresses gives is left as it was, the
    others are fetched, and an `Error` at the end names each that is missing and why; the next call fetches those
    alone. `progress( file, state )` hears each file: "present", or "fetching" and then "fetched" or "not fetched".
    """
    files = _chosen(sets, names)
    directory = pathlib.Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    paths, failed = [], []
    for file in files:
        path = directory / file.name
        paths.append(path)
        if _there(file, path, max_age):
            if progress is not None:
                progress(file, "present")
            continue
        if progress is not None:
            progress(file, "fetching")
        state = "fetched"
        try:
            _fetch_one(file, path)
        except Error as e:
            failed.append(str(e))
            state = "not fetched"
        if progress is not None:
            progress(file, state)
    if failed:
        raise Error("\n".join(failed))
    return paths


def missing(directory, sets: str | Iterable[str] = ("earth",), *, names: str | Iterable[str] = ()) -> list[str]:
    """The names of the files of the `sets` and the named ones that are not in `directory` as the catalogue has them:
    not there, or not with their checksum (a file without one counts as there at any age)."""
    directory = pathlib.Path(directory)
    return [file.name for file in _chosen(sets, names) if not _there(file, directory / file.name, None)]
