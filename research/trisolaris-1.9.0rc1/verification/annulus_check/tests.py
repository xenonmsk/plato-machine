"""Adversarial tests of the independent checker."""

import copy
import json
import subprocess
import unittest

import check
import cover

ROWS, TABLE, TESTS = check.inputs()
EDGE = json.loads(check.SAMPLE.read_text())
FAMILY = json.loads(cover.SAMPLE.read_text())


def change(record, line, text="0 0"):
    f = record["raw"].splitlines()
    f[line] = text
    raw = "\n".join(f) + "\n"
    key = "edge_sha256" if "edge_sha256" in record else "sha256"
    return dict(record, raw=raw, **{key: check.digest(raw.encode())})


class Verification(unittest.TestCase):
    def test_full_grid(self):
        self.assertEqual(len(check.check(ROWS, TABLE, TESTS, EDGE)), 30)
        self.assertLess(max(cover.audit(FAMILY)), check.Q(71, 100))

    def test_rehashed_zero_guards(self):
        for j in (25, 26, 27, 28):
            with self.subTest(j=j), self.assertRaises(ValueError):
                check.check(ROWS, TABLE, TESTS, [change(EDGE[0], j), *EDGE[1:]])
        for j in range(21, 26):
            with self.subTest(j=j), self.assertRaises(ValueError):
                cover.audit([change(FAMILY[0], j), *FAMILY[1:]])

    def test_wrong_start_or_tangent(self):
        f = copy.deepcopy(EDGE)
        f[0]["worker_input"] = f[1]["worker_input"]
        with self.assertRaises(ValueError):
            check.check(ROWS, TABLE, TESTS, f)
        g = [dict(FAMILY[0], request=FAMILY[1]["request"]), *FAMILY[1:]]
        with self.assertRaises(ValueError):
            cover.audit(g)

    def test_partition(self):
        for records in (FAMILY[:-1], [FAMILY[1], *FAMILY[1:]], FAMILY[::-1]):
            with self.assertRaises(ValueError):
                cover.audit(records)

    def test_containment(self):
        for row in ROWS:
            p, n = row["inputs"][:2]
            if p >= 48 * abs(n):
                cover.link(row)
            else:
                with self.assertRaises(ValueError):
                    cover.link(row)

    def test_failed_contraction(self):
        huge = f"{check.S:x} {check.S:x}"
        with self.assertRaises(ValueError):
            check.verify(ROWS[0], change(EDGE[0], 1, huge)["raw"])
        with self.assertRaises(ValueError):
            cover.audit([change(FAMILY[0], 1, huge), *FAMILY[1:]])

    def test_primary_disjoint(self):
        for field in ("period", "thickness", "oscillation", "ratio"):
            table = [
                dict(TABLE[0], **{field + "_lo": "1000000", field + "_hi": "1000000"}),
                *TABLE[1:],
            ]
            with self.assertRaises(ValueError):
                check.check(ROWS, table, TESTS, EDGE)

    @unittest.skipUnless(
        (check.HERE / "build/edges").exists(), "build the native verifier first"
    )
    def test_native_rejects_reversed_rotation(self):
        reversed_sign = "-1\n" + EDGE[0]["worker_input"].split("\n", 1)[1]
        result = subprocess.run(
            [check.HERE / "build/edges"], input=reversed_sign, capture_output=True, text=True
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("winding or separation", result.stderr)

    @unittest.skipUnless(
        (check.HERE / "build/probe").exists(), "build the arithmetic probe first"
    )
    def test_integer_rounding(self):
        from itertools import product

        M = check.S
        raw = [-3 * M - 1, -M, -1, 0, 2**170, M, 2 * M + 1]
        xs = [(x, y) for x in raw for y in raw if x <= y]
        cases = list(product(xs, xs))

        def run(data):
            return subprocess.run(
                [check.HERE / "build/probe"],
                input=str(len(data))
                + "\n"
                + "".join(f"{a:x} {b:x} {c:x} {d:x}\n" for (a, b), (c, d) in data),
                text=True,
                capture_output=True,
            )

        answer = run(cases)
        self.assertEqual(answer.returncode, 0)
        rows = iter(answer.stdout.splitlines())

        def read():
            return tuple(int(x, 16) for x in next(rows).split())

        for (a, b), (c, d) in cases:
            v = [a * c, a * d, b * c, b * d]
            self.assertEqual(read(), (min(v) // M, -((-max(v)) // M)))
            self.assertEqual(read(), (a // 31, -((-b) // 31)))
            if c > 0:
                self.assertEqual(read(), (M * M // d, M * M // c + 1))
                lo, hi = read()
                self.assertTrue(lo * lo <= M * c < (lo + 1) ** 2)
                self.assertTrue((hi - 1) ** 2 <= M * d < hi * hi)
        self.assertEqual(list(rows), [])
        self.assertNotEqual(run([((M, M), (1, 1))]).returncode, 0)
        x = 2**251
        self.assertNotEqual(run([((x, x), (x, x))]).returncode, 0)


if __name__ == "__main__":
    unittest.main()
