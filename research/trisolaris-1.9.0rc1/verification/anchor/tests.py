"""Mutation and identity checks for the analytic chart transfer."""

import copy
import json
import subprocess
import unittest

from anchor import CAPS, HERE, Box, K, Q, check_limits, modes, parse, projection, review, table
from local import audit


class FourierTransfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "receipts.json").read_bytes())
        cls.first = cls.data[0]
        cls.local = json.loads((HERE / "local.json").read_bytes())

    def test_populations(self):
        for extra, count in ((False, 38), (True, 16)):
            rows = table(extra)
            self.assertEqual(len(rows), count)
            for row in rows:
                for k, bound in CAPS.items():
                    self.assertLess(Q(row[k]), bound)

    def test_launch_tamper(self):
        for k in ("launch", "record", "sha256", "source"):
            data = copy.deepcopy(self.data)
            data[0][k] += "0"
            with self.assertRaises(ValueError):
                review(data)

    def test_missing_mode(self):
        lines = self.first["record"].splitlines()
        for i in (0, 1, 5, 10, -1):
            item = lines.copy()
            item.pop(i)
            with self.assertRaises(ValueError):
                parse(self.first["inputs"], "\n".join(item))

    def test_fresh_query_format(self):
        from assess import result, verify

        root = json.loads((HERE.parent / "asymmetric/receipts.json").read_bytes())[0]
        self.assertEqual(verify(result(root, self.first, CAPS)), "inside")
        alt = result(root, self.first, {**CAPS, "x_odd": Q(1, 1000)})
        self.assertEqual(verify(alt), "unresolved")
        alt["status"] = "inside"
        with self.assertRaises(ValueError):
            verify(alt)

    def test_signed_mode(self):
        a, b, c, p, n = self.first["inputs"][:5]
        t = parse(self.first["inputs"], self.first["record"])
        with self.assertRaises(ValueError):
            projection(t, a, b, Box(c), Box(p), -n)

    def test_parseval_deficit(self):
        t = parse(self.first["inputs"], self.first["record"])
        t["xd"] = Box(0)
        with self.assertRaises(ValueError):
            modes(t, "x", [Box(1)])

    def test_one_harmonic(self):
        z = {f"x{k}": Box(0) for k in range(-K, K + 1)}
        z["x0"] = Box(1)
        z["x-3"] = Box(Q(1, 4))
        z["xd"] = Box(Q(9, 16))
        co, tail = modes(z, "x", [Box(Q(5, 4)), Box(Q(3, 4))])
        self.assertEqual(tail, 0)
        self.assertEqual(co[-3].lo, Q(1, 4))
        with self.assertRaises(ValueError):
            modes(z, "x", [Box(Q(3, 4))])

    def test_strict(self):
        for key in CAPS:
            row = {k: 0 for k in CAPS}
            row[key] = CAPS[key]
            with self.assertRaises(ValueError):
                check_limits(row)

    def test_local_count(self):
        data = audit(self.local)
        self.assertEqual(len(data), 18)
        self.assertEqual(
            {(t["study"], t["box"], t["sense"]) for t in data},
            {(i, k, n) for i in range(3) for k in range(3) for n in (1, -1)},
        )

    @unittest.skipUnless((HERE / "build/spectrum").is_file(), "build native worker first")
    def test_bad_orientation(self):
        r = self.first
        args = [*r["inputs"][:4], -r["inputs"][4]]
        proc = subprocess.run(
            [HERE / "build/spectrum", *map(str, args)],
            input=r["launch"],
            text=True,
            capture_output=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("initial state", proc.stderr)


if __name__ == "__main__":
    unittest.main()
