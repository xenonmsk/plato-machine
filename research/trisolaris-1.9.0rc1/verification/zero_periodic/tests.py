"""Coverage, sign and input rejection controls."""

import copy
import json
import unittest

from audit import ABOVE, HERE, MASSES, Q, decision, graph, study


class Fold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((HERE / "receipts.json").read_bytes())

    def test_record(self):
        self.assertEqual(study(self.rows), json.loads((HERE / "results.json").read_bytes()))

    def test_counts(self):
        s, _, _, h, _, c = graph(*[r["receipt"] for r in self.rows[:2]])
        for q, target in (
            (Q(MASSES[2]), "two"),
            (Q(ABOVE), "none"),
            (s[2].lo, "unresolved"),
            (Q(1), "outside"),
        ):
            self.assertEqual(decision(q, s, h, c), target)

    def test_mislabelled(self):
        rows = copy.deepcopy(self.rows)
        rows[-1]["arguments"][0] = ABOVE
        with self.assertRaises(ValueError):
            study(rows)

    def test_fields(self):
        for n, key in (
            (0, "C00"),
            (0, "rest"),
            (1, "lever"),
            (6, "gap2"),
            (7, "trace"),
            (6, "angle"),
        ):
            rows = copy.deepcopy(self.rows)
            lines = rows[n]["receipt"].splitlines()
            i = next(i for i, t in enumerate(lines) if t.startswith(key + " "))
            lines[i] = key + " 0 0 0 0"
            rows[n]["receipt"] = "\n".join(lines)
            with self.assertRaises(ValueError):
                study(rows)

    def test_topology(self):
        rows = copy.deepcopy(self.rows)
        rows[1]["receipt"] = rows[1]["receipt"].replace("3123\n", "3113\n")
        with self.assertRaises(ValueError):
            study(rows)


if __name__ == "__main__":
    unittest.main()
