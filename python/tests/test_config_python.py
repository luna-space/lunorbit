# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Tables declared in Python (spec 0032 section 8.4, increment 5.4): every field kind read, every error collected and
located as lunorbit's are, one_of, free values and ranges, block style, and the table document and JSON Schema of a
Python table."""

import json
import unittest

from lunorbit import config
from lunorbit.config import (
    FREE,
    Range,
    ReadError,
    Table,
    boolean,
    bounds,
    choice,
    epoch,
    integer,
    number,
    one_of,
    part,
    quantity,
    ratio,
    section,
    sections,
    text,
    values,
)

from test_config_tables import check_document

ORBIT = Table(
    "Orbit",
    "An orbit.",
    [
        quantity("altitude", "km", "Its altitude: a circle.", above=0, free=True, range=True),
        quantity("semi_major_axis", "km", "Its semi-major axis.", above=0),
        number("eccentricity", "Its eccentricity.", default=0.0, at_least=0, below=1),
        quantity("perigee_altitude", "km", "Its perigee's altitude.", above=0),
        quantity("apogee_altitude", "km", "Its apogee's altitude.", above=0),
        one_of(
            "size",
            [["altitude", "eccentricity"], ["semi_major_axis", "eccentricity"], ["perigee_altitude", "apogee_altitude"]],
            "the orbit's size",
        ),
        quantity("inclination", "deg", "Its inclination.", default=0.0, at_least=0, at_most=180,
                 form={"label": "Inclination", "group": "plane"}),
        epoch("epoch", "Its epoch.", default=None),
    ],
)
SPACECRAFT = Table(
    "Spacecraft",
    "The spacecraft.",
    [
        quantity("mass", "kg", "Its wet mass.", above=0),
        values("thrust", quantity("", "mN", above=0), "The thrust levels."),
        ratio("margin", "The propellant's margin.", default=0.05, percent=True, at_most=1),
        ratio("duty", "The thrust's share of a revolution.", default=1.0, above=0, at_most=1),
        choice("engine", ["hall", "gridded"], "The engine.", default="hall"),
        boolean("eclipses", "Coasts in the Earth's shadow.", default=True),
        integer("nodes", "The law's nodes.", default=16, at_least=2, form={"advanced": True}),
    ],
)
PHASE = Table("Phase", "A phase.", [quantity("duration", "d", "Its duration.", above=0)])
DESIGN = Table(
    "Design",
    "A design.",
    [
        text("name", "Its name."),
        section("start", ORBIT, "Where it starts."),
        section("target", ORBIT, "Where it ends."),
        section("spacecraft", SPACECRAFT),
        sections("phases", PHASE, optional=True),
        section("options", Table("Options", "Options.", [boolean("gpu", "On the GPU.", default=False)])),
        section("extra", Table("Extra", "Extra.", [number("x", "x.")]), optional=True),
    ],
    kind="design",
)

GOOD = """kind: design
name: Simple
start:
  altitude: 400 km
  epoch: 2027-01-01T00:00:00 TDB
target:
  semi_major_axis: 7500 km
  eccentricity: 0.001
  inclination: 53 deg
spacecraft:
  mass: 150 kg
  thrust:
    - 15 mN
    - 0.02 N
  margin: 5 %
  duty: 80 %
phases:
  - duration: 3 d
  - duration: 12 h
"""


def errors(text, table=DESIGN, path="case.yaml"):
    try:
        config.read(text, table, path)
    except ReadError as e:
        return [str(x) for x in e.errors]
    raise AssertionError("read without an error")


class ReadValues(unittest.TestCase):
    def test_every_kind(self):
        v = config.read(GOOD, DESIGN, "case.yaml")
        self.assertEqual(v["name"], "Simple")
        self.assertEqual(v["start"]["altitude"], 400.0)
        self.assertEqual(v["start"]["eccentricity"], 0.0)
        self.assertEqual(v["start"]["epoch"], "2027-01-01T00:00:00 TDB")
        self.assertIsNone(v["start"]["semi_major_axis"])
        self.assertEqual(v["target"]["semi_major_axis"], 7500.0)
        self.assertEqual(v["target"]["inclination"], 53.0)
        self.assertIsNone(v["target"]["epoch"])
        sc = v["spacecraft"]
        self.assertEqual(sc["mass"], 150.0)
        self.assertEqual(sc["thrust"], [15.0, 20.0])
        self.assertEqual(sc["margin"], 0.05)
        self.assertEqual(sc["duty"], 0.8)
        self.assertEqual(sc["engine"], "hall")
        self.assertIs(sc["eclipses"], True)
        self.assertEqual(sc["nodes"], 16)
        self.assertEqual([p["duration"] for p in v["phases"]], [3.0, 0.5])
        # A section left out whose table has no required field: its defaults; an optional one: None.
        self.assertIs(v["options"]["gpu"], False)
        self.assertFalse(v.has("options"))
        self.assertIsNone(v["extra"])

    def test_places(self):
        v = config.read(GOOD, DESIGN, "case.yaml")
        self.assertEqual(v["start"].chosen("size"), "altitude")
        self.assertEqual(v["target"].chosen("size"), "semi_major_axis")
        self.assertTrue(v["target"].has("eccentricity"))
        self.assertFalse(v["start"].has("eccentricity"))
        self.assertEqual(v["target"].where("eccentricity"), "case.yaml:8:17: target.eccentricity")
        # A key left out: the mapping's own place, its key's (as lunorbit places a missing key).
        self.assertEqual(v["target"].where("altitude"), "case.yaml:6:1: target.altitude")
        e = v["target"].error("inclination", "too steep for the launcher")
        self.assertIsInstance(e, ReadError)
        self.assertEqual(str(e), "case.yaml:9:16: config: target.inclination: too steep for the launcher")
        self.assertEqual(v["phases"][1].where("duration"), "case.yaml:19:15: phases[1].duration")

    def test_as_dict(self):
        v = config.read("altitude: free\n", ORBIT).as_dict()
        self.assertEqual(v["altitude"], "free")
        v = config.read("altitude:\n  min: 300 km\n", ORBIT).as_dict()
        self.assertEqual(v["altitude"], {"min": 300.0, "max": None})

    def test_free_and_range(self):
        self.assertIs(config.read("altitude: free\n", ORBIT)["altitude"], FREE)
        v = config.read("altitude:\n  min: 300 km\n  max: 500000 m\n", ORBIT)
        self.assertEqual(v["altitude"], Range(300.0, 500.0))
        self.assertEqual(config.read("altitude:\n  max: 500 km\n", ORBIT)["altitude"], Range(None, 500.0))
        # free and a range where the field allows them alone.
        self.assertIn("'free' needs a unit", errors("semi_major_axis: free\n", ORBIT, "")[0])
        self.assertIn("expected a value with its unit (km), got a mapping",
                      errors("semi_major_axis:\n  min: 1 km\n", ORBIT, "")[0])

    def test_data(self):
        # A document given as data (a form's, or YAML parsed elsewhere): the same values, errors by path alone.
        data = {
            "kind": "design",
            "name": "Simple",
            "start": {"altitude": "400 km", "epoch": "2027-01-01T00:00:00 TDB"},
            "target": {"semi_major_axis": "7500 km", "eccentricity": 0.001, "inclination": "53 deg"},
            "spacecraft": {"mass": "150 kg", "thrust": ["15 mN", "0.02 N"], "margin": "5 %", "duty": "80 %"},
            "phases": [{"duration": "3 d"}, {"duration": "12 h"}],
        }
        self.assertEqual(config.read(data, DESIGN, "case.yaml").as_dict(),
                         config.read(GOOD, DESIGN, "case.yaml").as_dict())
        self.assertIs(config.read({"altitude": "free"}, ORBIT)["altitude"], FREE)
        data["target"]["inclination"] = "53 km"
        data["spacecraft"]["nodes"] = 1
        try:
            config.read(data, DESIGN, "case.yaml")
        except ReadError as e:
            self.assertEqual([x.path for x in e.errors], ["target.inclination", "spacecraft.nodes"])
            self.assertEqual({(x.line, x.column) for x in e.errors}, {(0, 0)})
            self.assertTrue(str(e.errors[1]).startswith("case.yaml: config: spacecraft.nodes: 1 must be at least 2"),
                            str(e.errors[1]))
        else:
            raise AssertionError("read without an error")

    def test_kinds_by_mapping(self):
        other = Table("Other", "Another kind.", [number("x", "x.")], kind="other")
        v = config.read("kind: other\nx: 2\n", {"design": DESIGN, "other": other})
        self.assertEqual(v["x"], 2.0)
        self.assertIs(v.table, other)


class ReadErrors(unittest.TestCase):
    def test_collected_and_located(self):
        bad = """kind: design
name: Simple
start:
  altitde: 400 km
target:
  altitude: 300 km
  semi_major_axis: 7500 kg
  apogee_altitude: 300 km
  inclination: 190 deg
spacecraft:
  mass: -1 kg
  thrust: 15 mN
  margin: 0.05
  duty: 0 %
  engine: hal
  eclipses: yes
  nodes: 1.5
phases:
  - duration: 3
"""
        self.assertEqual(
            errors(bad),
            [
                "case.yaml:3:1: config: start: missing one of 'altitude', 'semi_major_axis', 'perigee_altitude' "
                "(the orbit's size)",
                "case.yaml:4:3: config: start.altitde: unknown key 'altitde' (expected: altitude, semi_major_axis, "
                "eccentricity, perigee_altitude, apogee_altitude, inclination, epoch); did you mean 'altitude'?",
                "case.yaml:7:20: config: target.semi_major_axis: give one of 'altitude', 'semi_major_axis', "
                "'perigee_altitude' (the orbit's size): 'altitude' is given too",
                "case.yaml:8:20: config: target.apogee_altitude: 'apogee_altitude' goes with 'perigee_altitude', "
                "not with 'altitude' (the orbit's size)",
                "case.yaml:9:16: config: target.inclination: 190 deg must be at most 180 deg",
                "case.yaml:11:9: config: spacecraft.mass: -1 kg must be greater than 0 kg",
                "case.yaml:12:11: config: spacecraft.thrust: expected a sequence of values, one a line ('- ...'), "
                "got a value",
                "case.yaml:13:11: config: spacecraft.margin: '0.05': a percentage with its sign ('5 %')",
                "case.yaml:14:9: config: spacecraft.duty: 0 % must be greater than 0",
                "case.yaml:15:11: config: spacecraft.engine: unknown choice 'hal' (one of: hall, gridded); "
                "did you mean 'hall'?",
                "case.yaml:16:13: config: spacecraft.eclipses: 'yes' is not true or false",
                "case.yaml:17:10: config: spacecraft.nodes: '1.5' is not an integer",
                "case.yaml:19:15: config: phases[0].duration: '3' needs a unit of time (d)",
            ],
        )

    def test_missing_and_kind(self):
        self.assertEqual(
            errors("kind: design\n"),
            [
                "case.yaml:1:1: config: missing key 'name'",
                "case.yaml:1:1: config: missing key 'start'",
                "case.yaml:1:1: config: missing key 'target'",
                "case.yaml:1:1: config: missing key 'spacecraft'",
            ],
        )
        self.assertEqual(errors("name: x\n"), ["case.yaml:1:1: config: missing key 'kind' (expected 'kind: design')"])
        self.assertEqual(
            errors("kind: desing\n"),
            ["case.yaml:1:7: config: kind: expected kind 'design', got 'desing'; did you mean 'design'?"],
        )
        self.assertEqual(errors("perigee_altitude: 300 km\n", ORBIT, ""),
                         ["1:1: config: missing key 'apogee_altitude'"])

    def test_wrong_dimension_and_range(self):
        self.assertEqual(errors("altitude: 3 kg\n", ORBIT, "o.yaml"),
                         ["o.yaml:1:11: config: altitude: unit 'kg' is a mass, expected a length (km)"])
        self.assertEqual(
            errors("altitude:\n  max: 300 km\n  min: 500 km\n  mid: 1 km\n", ORBIT, "o.yaml"),
            [
                "o.yaml:1:1: config: altitude: the max must be at least the min, 500 km",
                "o.yaml:4:3: config: altitude.mid: unknown key 'mid' (expected: min, max); did you mean 'min'?",
            ],
        )
        self.assertEqual(errors("altitude:\n  min: -1 km\n", ORBIT, "o.yaml"),
                         ["o.yaml:2:8: config: altitude.min: -1 km must be greater than 0 km"])

    def test_block_style_only(self):
        found = errors("kind: design\nname: x\nstart: {altitude: 400 km}\ntarget:\n  altitude: 500 km\n"
                       "spacecraft:\n  mass: 1 kg\n  thrust: [1 mN]\n")
        self.assertEqual(
            found,
            [
                "case.yaml:3:1: config: flow style ({...} or [...]): write it in block style, one entry a line",
                "case.yaml:8:3: config: flow style ({...} or [...]): write it in block style, one entry a line",
            ],
        )

    def test_not_yaml(self):
        self.assertEqual(errors("kind: design\nname: [x\n"), ["case.yaml:3:1: config.yaml: missing terminating ]"])
        self.assertEqual(errors("- a\n", ORBIT), ["case.yaml:1:1: config: expected a mapping at the top, got a sequence"])
        self.assertEqual(errors("a: 1\na: 2\n", Table("T", "T.", [number("a", "a.")])),
                         ["case.yaml:2:1: config: a: duplicate key 'a'"])


PATH = Table(
    "Path",
    "Bounds along the way.",
    [
        bounds("perigee_altitude", quantity("", "km", at_least=0.0), "The perigee's altitude."),
        bounds("eccentricity", number("", at_least=0.0, below=1.0), "The eccentricity."),
    ],
)
SWEEP = Table(
    "Sweep",
    "A sweep of a design.",
    [part("design", DESIGN, "The design: its file, or in place."), integer("count", "Count.", default=2)],
    kind="sweep",
)


class Parts(unittest.TestCase):
    def test_bounds(self):
        v = config.read("perigee_altitude:\n  min: 200 km\neccentricity:\n  max: 0.1\n", PATH)
        self.assertEqual(v["perigee_altitude"], Range(200.0, None))
        self.assertEqual(v["eccentricity"], Range(None, 0.1))
        self.assertIsNone(config.read("eccentricity:\n  max: 0.1\n", PATH)["perigee_altitude"])
        self.assertEqual(
            errors("perigee_altitude: 200 km\neccentricity:\n  max: 1.5\n", PATH, "p.yaml"),
            [
                "p.yaml:1:19: config: perigee_altitude: expected a mapping of min and max, either left out where "
                "open, got a value",
                "p.yaml:3:8: config: eccentricity.max: 1.5 must be less than 1",
            ],
        )

    def test_part(self):
        self.assertEqual(config.read("kind: sweep\ndesign: case.yaml\n", SWEEP)["design"], "case.yaml")
        v = config.read("kind: sweep\ndesign:\n" + "".join(f"  {line}\n" for line in GOOD.splitlines()), SWEEP)
        self.assertEqual(v["design"]["spacecraft"]["thrust"], [15.0, 20.0])
        self.assertEqual(v["design"].where("name"), "4:9: design.name")
        found = errors("kind: sweep\ndesign:\n  kind: budget\n  name: x\n", SWEEP, "s.yaml")
        self.assertEqual(found[0], "s.yaml:2:1: config: design: missing key 'start'")
        self.assertIn("s.yaml:3:9: config: design.kind: expected kind 'design', got 'budget'", found)
        self.assertEqual(errors("kind: sweep\n", SWEEP, "s.yaml"), ["s.yaml:1:1: config: missing key 'design'"])

    def test_documents(self):
        d = config.tables(PATH)
        self.assertEqual(
            d["types"]["Path"]["fields"][0],
            {
                "key": "perigee_altitude", "doc": "The perigee's altitude.", "type": "bounds",
                "item": {"type": "quantity", "unit": "km", "dimension": "length", "units": ["km", "m"],
                         "lower": {"value": 0.0, "exclusive": False}},
                "required": False,
            },
        )
        self.assertEqual(config.schema(PATH)["properties"]["eccentricity"]["description"],
                         "The eccentricity. At least 0 and less than 1.")
        d = config.tables(SWEEP)
        self.assertEqual(d["types"]["Sweep"]["fields"][0]["type"], "part")
        self.assertIn("Orbit", d["types"])
        self.assertEqual(config.schema(SWEEP)["properties"]["design"]["anyOf"][1], {"$ref": "#/$defs/Design"})

    def test_defaults_in_usual_units(self):
        import math

        t = Table("T", "T.", [
            quantity("rate", "rad/s", "Rate.", default=math.radians(0.5), units=("deg/s", "rad/s")),
            quantity("tolerance", "deg", "Tolerance.", default=math.degrees(1e-6)),
            ratio("margin", "Margin.", default=0.05, percent=True, at_most=0.95),
        ])
        fields = {f["key"]: f for f in config.tables(t)["types"]["T"]["fields"]}
        self.assertEqual(fields["rate"]["default"], "0.5 deg/s")
        self.assertEqual(fields["tolerance"]["default"], "5.729577951308232e-05 deg")
        self.assertEqual(fields["margin"]["default"], "5 %")
        self.assertIn("at most 95 %", config.schema(t)["properties"]["margin"]["description"].lower())


class Declarations(unittest.TestCase):
    def test_refused(self):
        with self.assertRaises(ValueError):
            Table("T", "T.", [number("a", "a."), number("a", "again.")])
        with self.assertRaises(ValueError):
            Table("T", "T.", [number("a", "a."), one_of("g", [["a"], ["b"]])])
        with self.assertRaises(ValueError):
            number("a", "a.", at_least=0, above=0)
        with self.assertRaises(ValueError):
            choice("c", ["x", "y"], default="z")
        with self.assertRaises(ValueError):
            quantity("q", "furlong")
        with self.assertRaises(ValueError):
            number("a", "a.", form={1: "one"})
        with self.assertRaises(ValueError):
            config.bounds("b", text("", "Text."))
        twin = Table("Orbit", "Another orbit.", [number("x", "x.")])
        with self.assertRaises(ValueError):
            config.tables(Table("T", "T.", [section("a", ORBIT), section("b", twin)]))


class Documents(unittest.TestCase):
    def test_table_document(self):
        d = config.tables(DESIGN)
        check_document(d, "design")
        self.assertEqual(d["root"], "Design")
        self.assertEqual(list(d["types"]), ["Design", "Orbit", "Spacecraft", "Phase", "Options", "Extra"])
        self.assertEqual(d["types"]["Design"]["kind"], "design")
        fields = {f["key"]: f for f in d["types"]["Orbit"]["fields"]}
        self.assertEqual(
            fields["altitude"],
            {
                "key": "altitude", "doc": "Its altitude: a circle.", "type": "quantity", "unit": "km",
                "dimension": "length", "units": ["km", "m"], "free": True, "range": True, "required": False,
                "one_of": "size", "lower": {"value": 0.0, "exclusive": True},
            },
        )
        self.assertEqual(fields["inclination"]["default"], "0 deg")
        self.assertEqual(fields["inclination"]["form"], {"label": "Inclination", "group": "plane"})
        self.assertEqual(d["types"]["Orbit"]["one_of"][0]["groups"][2], ["perigee_altitude", "apogee_altitude"])
        sc = {f["key"]: f for f in d["types"]["Spacecraft"]["fields"]}
        self.assertEqual(sc["thrust"]["item"]["unit"], "mN")
        self.assertEqual(sc["margin"]["default"], "5 %")
        self.assertTrue(sc["margin"]["percent"])
        self.assertEqual(sc["engine"]["choices"], ["hall", "gridded"])
        top = {f["key"]: f for f in d["types"]["Design"]["fields"]}
        self.assertTrue(top["start"]["required"])
        self.assertFalse(top["options"]["required"])
        self.assertFalse(top["phases"]["required"])
        # Left out, an optional section is none (no `optional` where it reads as its table's defaults).
        self.assertTrue(top["extra"]["optional"])
        self.assertTrue(top["phases"]["optional"])
        self.assertNotIn("optional", top["options"])
        json.dumps(d)

    def test_schema(self):
        s = config.schema(DESIGN)
        json.dumps(s)
        self.assertEqual(s["$schema"], "https://json-schema.org/draft/2020-12/schema")
        self.assertEqual(s["properties"]["kind"], {"const": "design", "description": "The document's kind."})
        self.assertEqual(s["required"], ["kind", "name", "start", "target", "spacecraft"])
        self.assertFalse(s["additionalProperties"])
        orbit = s["$defs"]["Orbit"]
        self.assertEqual([a.get("const") for a in orbit["properties"]["altitude"]["anyOf"]], [None, "free", None])
        self.assertEqual(orbit["allOf"][0]["oneOf"][1], {"required": ["semi_major_axis"]})
        self.assertEqual(
            orbit["properties"]["inclination"]["description"],
            "Its inclination. At least 0 deg and at most 180 deg. Unit: deg or another unit of angle.",
        )
        self.assertEqual(s["$defs"]["Spacecraft"]["properties"]["nodes"],
                         {"type": "integer", "minimum": 2.0, "description": "The law's nodes. At least 2."})


if __name__ == "__main__":
    unittest.main()
