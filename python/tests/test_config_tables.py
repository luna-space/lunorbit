# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""The field tables as data in Python (spec 0032 section 8.2, increment 5.1): every document kind's table document,
a class's own, and JSON."""

import json
import unittest

import lunorbit
from lunorbit.universe import Universe


def check_document(d, kind):
    assert d["root"] in d["types"], kind
    for name, t in d["types"].items():
        assert isinstance(t["doc"], str) and t["doc"], (kind, name)
        keys = [f["key"] for f in t["fields"]]
        assert len(keys) == len(set(keys)), (kind, name)
        for f in t["fields"]:
            assert isinstance(f["required"], bool), (kind, name, f["key"])
            assert f["type"] in TYPES, (kind, name, f["key"], f["type"])
            for reached in (f.get("of"), (f.get("item") or {}).get("of")):
                if reached is not None and f["type"] != "reference":
                    assert reached in d["types"], (kind, name, f["key"], reached)
            for a in f.get("alternatives", []) + (f.get("item") or {}).get("alternatives", []):
                assert a["of"] in d["types"], (kind, name, f["key"], a["of"])


TYPES = {
    "number", "integer", "boolean", "text", "path", "quantity", "ratio", "choice", "epoch", "adjustable", "line",
    "reference", "object", "variant", "list", "named_list", "keyed_list", "vector", "matrix", "value", "part",
}


class Tables(unittest.TestCase):
    def test_every_kind(self):
        assert lunorbit.config.kinds() == [
            "universe", "trajectory", "problem", "scenario", "model", "run", "plan", "passes", "events", "tle",
            "ephemeris",
        ]
        for kind in lunorbit.config.kinds():
            d = lunorbit.config.tables(kind)
            check_document(d, kind)
            assert json.loads(json.dumps(d)) == d
            root = d["types"][d["root"]]
            assert root.get("kind") == kind, kind

    def test_a_class_and_its_kind(self):
        universe = lunorbit.config.tables("universe")
        assert Universe.table() == universe
        thruster = universe["types"]["Thruster"]
        thrust = next(f for f in thruster["fields"] if f["key"] == "thrust")
        assert thrust["type"] == "adjustable"
        assert thrust["value"]["unit"] == "kN"
        assert thrust["value"]["units"] == ["N", "mN", "kN"]
        assert thruster["key"] == "name"
        trajectory = lunorbit.config.tables("trajectory")
        arc = trajectory["types"][trajectory["root"]]
        assert arc["kind"] == "trajectory"
        problem = lunorbit.config.tables("problem")
        constraints = next(
            f for f in problem["types"][problem["root"]]["fields"] if f["key"] == "constraints"
        )
        assert constraints["type"] == "keyed_list"
        assert constraints["item"]["type"] == "line"
        both = lunorbit.config.tables("scenario")
        assert both["root"] == "Scenario"
        parts = {f["key"]: f for f in both["types"]["Scenario"]["fields"]}
        assert parts["universe"]["of"] == universe["root"] and parts["universe"]["required"]
        assert parts["problem"]["of"] == problem["root"] and not parts["problem"]["required"]
        model = lunorbit.config.tables("model")
        assert lunorbit.model.ModelDescription.table() == model

    def test_an_unknown_kind(self):
        with self.assertRaisesRegex(ValueError, "did you mean 'trajectory'"):
            lunorbit.config.tables("trajectroy")


if __name__ == "__main__":
    unittest.main()
