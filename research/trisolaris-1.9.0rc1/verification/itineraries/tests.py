"""Stored-data checks and rejection tests. No new integration."""

import copy
import unittest

import first
import periodic
import prefix
from word_bounds import HERE, domain, read


class Prefix(unittest.TestCase):
    def setUp(self):
        self.row = read(HERE / "unequal-first.json")
        self.q = dict(word="2", cell=self.row["input"], deadline="1", depth=1, budget=5)
        self.node = dict(record=self.row)

    def test_box(self):
        first.check(self.row, 2)
        first.check(read(HERE / "equal-first.json"), 1)
        self.row["input"]["bits"] = 35
        with self.assertRaises(ValueError):
            first.check(self.row, 2)

    def test_ternary(self):
        self.assertEqual(prefix.derive(self.q, self.node)["answer"], "realized")
        self.assertEqual(prefix.derive(dict(self.q, word="1"), self.node)["answer"], "excluded")
        self.assertEqual(
            prefix.derive(dict(self.q, deadline=".4"), self.node)["answer"], "excluded"
        )
        self.assertEqual(
            prefix.verdict(dict(self.q, deadline=".40482573263"), self.row), "unresolved"
        )

    def test_subdivision(self):
        boxes = list(prefix.children(self.q["cell"], 1))
        self.assertEqual(len(boxes), 4)
        xs = {domain(x)[0]["x"] for x in boxes}
        a, b = domain(self.q["cell"])[0]["x"]
        self.assertEqual(xs, {(a, (a + b) / 2), ((a + b) / 2, b)})
        nodes = [dict(unresolved="budget") for _ in boxes]
        tree = dict(children=nodes)
        self.assertEqual(prefix.derive(self.q, tree)["relative_area"], ["0", "1"])
        nodes[0] = dict(record=dict(self.row, input=boxes[0]))
        self.assertEqual(prefix.derive(self.q, tree)["relative_area"], ["1/4", "1"])
        self.assertEqual(prefix.derive(dict(self.q, word="1"), tree)["answer"], "unresolved")
        nodes.reverse()
        with self.assertRaises(ValueError):
            prefix.derive(self.q, tree)
        nodes.pop()
        with self.assertRaises(ValueError):
            prefix.derive(self.q, tree)

    def test_tamper(self):
        obj = dict(
            format=prefix.FORMAT,
            credit=prefix.CREDIT,
            query=self.q,
            tree=self.node,
            summary=prefix.derive(self.q, self.node),
        )
        self.assertEqual(prefix.review(obj)["answer"], "realized")
        obj["summary"]["answer"] = "excluded"
        with self.assertRaises(ValueError):
            prefix.review(obj)
        for k, v in (("word", "3x"), ("word", ""), ("budget", False), ("deadline", "-1")):
            with self.assertRaises(ValueError):
                prefix.validate(dict(self.q, **{k: v}))


class Periodic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = periodic.examples()
        cls.info = periodic.example("s01", cls.rows["s01"], False)

    def test_queries(self):
        r = self.info
        self.assertEqual(periodic.decide(r, "3213223123"), "realized")
        self.assertEqual(periodic.decide(r, "3213223122"), "excluded")
        self.assertEqual(periodic.decide(r, "2132231233", True), "realized")
        self.assertEqual(periodic.decide(r, "2132231233"), "excluded")
        self.assertEqual(periodic.decide(r, "1231221321", True, True), "realized")

    def test_conditional_symmetry(self):
        fixed, possible = periodic.representations(
            "12", [["1", "2"], ["2", "3"], ["4", "5"]], True
        )
        self.assertEqual(fixed, possible)
        uncertain = dict(cycle="1122", mass_box=[["1", "2"], ["3", "4"], ["2", "3"]])
        self.assertEqual(periodic.decide(uncertain, "3322", True, True), "unresolved")

    def test_unbound(self):
        old = self.rows["s01"]
        bad = copy.deepcopy(old)
        bad["cell"]["input"]["x"] = "0"
        with self.assertRaisesRegex(ValueError, "contain"):
            periodic.example("s01", bad, False)
        bad = copy.deepcopy(old)
        bad["cell"]["input"]["masses"][0] = "1.05"
        with self.assertRaisesRegex(ValueError, "Mass"):
            periodic.example("s01", bad, False)
        bad = copy.deepcopy(old)
        bad["cell"]["events"][-1]["time"] = ["0.70", "0.71"]
        with self.assertRaisesRegex(ValueError, "bracket"):
            periodic.example("s01", bad, False)

    def test_mismatch(self):
        bad = copy.deepcopy(self.rows["s01"])
        bad["receipt_sha256"] = "0" * 64
        with self.assertRaises(ValueError):
            periodic.example("s01", bad, False)
        with self.assertRaises(ValueError):
            periodic.example("target", self.rows["s01"], False)


if __name__ == "__main__":
    unittest.main()
