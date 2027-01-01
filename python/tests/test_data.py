# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The public data files (spec 0042 section 4.7): the catalogue, `fetch` and `missing` on a double of the download,
and the command. No test downloads."""

import contextlib
import dataclasses
import hashlib
import io
import os
import pathlib
import tempfile
import time
import unittest
from unittest import mock

import lunorbit as lo
from lunorbit import data, data_cli

ROOT = pathlib.Path(__file__).resolve().parents[2]


def sha256(content: bytes) -> str:
    return hashlib.sha256(content).hexdigest()


class Catalogue(unittest.TestCase):
    def test_the_files(self):
        names = [f.name for f in data.FILES]
        self.assertEqual(len(names), len(set(names)))
        for f in data.FILES:
            with self.subTest(file=f.name):
                self.assertTrue(f.url.startswith("https://"))
                self.assertTrue(f.sets and all(s in data.SETS for s in f.sets))
                self.assertTrue(f.sha256 is None or len(f.sha256) == 64)
                self.assertTrue(f.about)
        for s in data.SETS:
            self.assertTrue(any(s in f.sets for f in data.FILES), s)
        self.assertIs(lo.data, data)

    def test_the_earths_set(self):
        """What the guide's universe of the Earth names (examples/scenario/first/earth.yaml)."""
        earth = [f.name for f in data.FILES if "earth" in f.sets]
        self.assertEqual(
            earth,
            ["de440s.bsp", "gm_de440.tpc", "pck00011.tpc", "tab5.2a.txt", "tab5.2b.txt", "tab5.2d.txt",
             "finals2000A.all", "EIGEN-5C.gfc"],
        )  # fmt: skip

    def test_against_the_builds_list(self):
        """The build's configuration downloads the same files for the tests: the same checksum by the same name."""
        listed = ROOT / "cmake" / "LunorbitDependencies.cmake"
        if not listed.is_file():
            self.skipTest("no checkout about the tests (an installed wheel's)")
        text = listed.read_text()
        for f in data.FILES:
            if f.sha256 is not None:
                with self.subTest(file=f.name):
                    self.assertIn(f.sha256, text)
                    self.assertIn(f.url.rsplit("/", 1)[1], text)


class Doubled(unittest.TestCase):
    """A catalogue of three small files and a download that writes what a URL holds."""

    CONTENT = {
        "https://example.invalid/a.bin": b"alpha",
        "https://example.invalid/b.txt": b"beta, updated by its publisher",
        "https://example.invalid/whole.tab": b"gamma and the rest of a long table",
    }

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.directory = pathlib.Path(folder.name) / "data"
        files = (
            data.DataFile("a.bin", "https://example.invalid/a.bin", sha256(b"alpha"), ("one",), "a fixed file"),
            data.DataFile("b.txt", "https://example.invalid/b.txt", None, ("one",), "an updated file"),
            data.DataFile(
                "c.tab", "https://example.invalid/whole.tab", sha256(b"gamma"), ("two",), "a table's start", 5
            ),
        )
        self.calls = []
        self.content = dict(self.CONTENT)

        def download(url, target, first_bytes):
            self.calls.append(url)
            content = self.content[url]
            target.write_bytes(content if first_bytes is None else content[:first_bytes])

        for name, value in (("FILES", files), ("SETS", ("one", "two")), ("_download", download)):
            patch = mock.patch.object(data, name, value)
            patch.start()
            self.addCleanup(patch.stop)

    def left(self):
        return sorted(p.name for p in self.directory.iterdir())


class Fetch(Doubled):
    def test_a_set_fetched_once(self):
        heard = []
        paths = data.fetch(self.directory, ("one",), progress=lambda f, state: heard.append((f.name, state)))
        self.assertEqual(paths, [self.directory / "a.bin", self.directory / "b.txt"])
        self.assertEqual(paths[0].read_bytes(), b"alpha")
        self.assertEqual(
            heard, [("a.bin", "fetching"), ("a.bin", "fetched"), ("b.txt", "fetching"), ("b.txt", "fetched")]
        )
        self.assertEqual(self.left(), ["a.bin", "b.txt"])
        heard.clear()
        self.calls.clear()
        self.assertEqual(data.fetch(self.directory, ("one",), progress=lambda f, s: heard.append(s)), paths)
        self.assertEqual((heard, self.calls), (["present", "present"], []))

    def test_sets_and_names_together(self):
        paths = data.fetch(self.directory, ("two",), names=("a.bin",))
        self.assertEqual([p.name for p in paths], ["a.bin", "c.tab"])  # the catalogue's order
        self.assertEqual(data.fetch(self.directory, (), names=("b.txt",)), [self.directory / "b.txt"])

    def test_the_first_bytes_alone(self):
        (path,) = data.fetch(self.directory, ("two",))
        self.assertEqual(path.read_bytes(), b"gamma")

    def test_a_wrong_checksum_is_refused(self):
        self.directory.mkdir()
        (self.directory / "a.bin").write_bytes(b"cut sh")  # a file cut short stays until a whole one replaces it
        self.content["https://example.invalid/a.bin"] = b"something else"
        with self.assertRaisesRegex(lo.Error, "a.bin: .*does not have the catalogue's checksum"):
            data.fetch(self.directory, ("one",))
        self.assertEqual(self.left(), ["a.bin", "b.txt"])  # no part file, and the other file fetched
        self.assertEqual((self.directory / "a.bin").read_bytes(), b"cut sh")
        self.content["https://example.invalid/a.bin"] = b"alpha"
        data.fetch(self.directory, ("one",))
        self.assertEqual((self.directory / "a.bin").read_bytes(), b"alpha")

    def test_a_download_that_fails(self):
        def refused(url, target, first_bytes):
            target.write_bytes(b"half")
            raise OSError("the connection was reset")

        with mock.patch.object(data, "_download", refused):
            with self.assertRaisesRegex(lo.Error, "a.bin: not fetched from https://example.invalid/a.bin: .*reset"):
                data.fetch(self.directory, ("one",))
        self.assertEqual(self.left(), [])

    def test_another_address(self):
        """Where the first address fails, gives nothing or another file, the next is tried; all failing, all are said."""
        mirror = "https://example.org/a.bin"
        first = dataclasses.replace(data.FILES[0], also=(mirror,))
        real = data._download

        def download(url, target, first_bytes):
            if url.startswith("https://example.invalid/a.bin") and self.down:
                raise OSError("no address")
            real(url, target, first_bytes)

        with mock.patch.object(data, "FILES", (first, *data.FILES[1:])), mock.patch.object(data, "_download", download):
            for self.down, given in ((True, b"alpha"), (False, b""), (False, b"another")):
                self.calls.clear()
                self.content.update({"https://example.invalid/a.bin": given, mirror: b"alpha"})
                (path,) = data.fetch(self.directory, (), names="a.bin")  # one name alone is that one
                self.assertEqual((path.read_bytes(), self.calls[-1]), (b"alpha", mirror))
                path.unlink()
            heard = []
            self.content[mirror] = b"a page that says sorry"
            with self.assertRaises(lo.Error) as raised:
                data.fetch(self.directory, "one", progress=lambda f, state: heard.append((f.name, state)))
        self.assertRegex(str(raised.exception), "^a.bin: what https://example.invalid/a.bin gave does not have .*; "
                                                "what https://example.org/a.bin gave does not have [^\n]*$")
        self.assertEqual(heard[1::2], [("a.bin", "not fetched"), ("b.txt", "fetched")])
        self.assertEqual(self.left(), ["b.txt"])
        self.assertEqual(data.missing(self.directory, "one"), ["a.bin"])

    def test_nothing_given_is_refused(self):
        self.content["https://example.invalid/b.txt"] = b""
        with self.assertRaisesRegex(lo.Error, "b.txt: .* gave nothing"):
            data.fetch(self.directory, (), names=("b.txt",))
        self.assertEqual(self.left(), [])

    def test_an_updated_file_is_fetched_again_when_old(self):
        (path,) = data.fetch(self.directory, (), names=("b.txt",))
        self.content["https://example.invalid/b.txt"] = b"beta, a week later"
        data.fetch(self.directory, (), names=("b.txt",))
        self.assertEqual(path.read_bytes(), b"beta, updated by its publisher")  # fresh: left
        old = time.time() - 8 * lo.DAY
        os.utime(path, (old, old))
        data.fetch(self.directory, (), names=("b.txt",), max_age=30 * lo.DAY)
        self.assertEqual(path.read_bytes(), b"beta, updated by its publisher")  # within its age: left
        self.assertEqual(data.missing(self.directory, (), names=("b.txt",)), [])  # there, at any age
        data.fetch(self.directory, (), names=("b.txt",))
        self.assertEqual(path.read_bytes(), b"beta, a week later")

    def test_what_is_not_the_catalogues(self):
        with self.assertRaisesRegex(ValueError, "no set three: the sets are one, two"):
            data.fetch(self.directory, ("one", "three"))
        with self.assertRaisesRegex(ValueError, "no file d.dat in the catalogue: it has a.bin, b.txt, c.tab"):
            data.missing(self.directory, names=("d.dat",), sets=())
        self.assertFalse(self.directory.exists())

    def test_https_alone(self):
        with mock.patch.object(data, "_download", self._real):
            with self.assertRaisesRegex(lo.Error, "https alone"):
                data._download("http://example.invalid/a.bin", self.directory / "a.bin", None)

    _real = staticmethod(data._download)


class Missing(Doubled):
    def test_missing(self):
        self.assertEqual(data.missing(self.directory, ("one", "two")), ["a.bin", "b.txt", "c.tab"])
        data.fetch(self.directory, ("one",))
        self.assertEqual(data.missing(self.directory, ("one", "two")), ["c.tab"])
        (self.directory / "a.bin").write_bytes(b"changed")
        self.assertEqual(data.missing(self.directory, ("one",)), ["a.bin"])
        self.assertEqual(self.calls, ["https://example.invalid/a.bin", "https://example.invalid/b.txt"])


class Command(Doubled):
    def run_command(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            status = data_cli.main([str(a) for a in argv])
        return status, out.getvalue(), err.getvalue()

    def test_list(self):
        status, out, _ = self.run_command("list")
        self.assertEqual(status, 0)
        self.assertEqual(
            out.splitlines(),
            ["a.bin  [one]  a fixed file", "b.txt  [one]  an updated file", "c.tab  [two]  a table's start"],
        )

    def test_fetch(self):
        status, out, _ = self.run_command("fetch", self.directory, "--set", "two", "--file", "a.bin")
        self.assertEqual(status, 0)
        self.assertEqual(out.splitlines(), ["a.bin: fetched", "c.tab: fetched", f"2 files in {self.directory}"])
        status, out, _ = self.run_command("fetch", self.directory, "--file", "a.bin")
        self.assertEqual(out.splitlines(), ["a.bin: present", f"1 files in {self.directory}"])

    def test_the_default_is_the_earths_set(self):
        with mock.patch.object(data, "fetch", return_value=[]) as fetch:
            self.assertEqual(self.run_command("fetch", self.directory)[0], 0)
        self.assertEqual(fetch.call_args.args[1], ["earth"])

    def test_an_error_is_status_1(self):
        status, _, err = self.run_command("fetch", self.directory, "--set", "three")
        self.assertEqual((status, err), (1, "lunorbit-data: no set three: the sets are one, two\n"))


if __name__ == "__main__":
    unittest.main()
