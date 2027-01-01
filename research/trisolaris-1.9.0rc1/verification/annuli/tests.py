"""Adversarial examples and an independent count by divisors."""

import json
import subprocess
import unittest
from decimal import Decimal
from fractions import Fraction

from audit import HERE, TEST, WORKER, audit, check_args, inspect, witness
from slab import count, link, verify

FOLDER = HERE / "sample"
ROWS = json.loads((FOLDER / "receipts.json").read_bytes())
SLAB = (FOLDER / "slab.txt").read_text()


def change(raw, key, replacement="0 0 0 0"):
    fields = raw.splitlines()
    i = next(i for i, row in enumerate(fields) if row.startswith(key + " "))
    fields[i] = key + " " + replacement
    return "\n".join(fields) + "\n"


class Checks(unittest.TestCase):
    def test_profiles(self):
        for args in (
            (16, 2, 80, 112),
            (16, 0, 80, 112),
            (32, True, 80, 112),
            (31, -1, 20, 148),
        ):
            with self.assertRaises(ValueError):
                check_args(*args)

    @unittest.skipUnless(WORKER.exists(), "native worker not built")
    def test_native_rejects_repetition(self):
        bad = subprocess.run([WORKER, "16", "2", "80", "112"], capture_output=True, text=True)
        self.assertEqual(bad.returncode, 2)
        self.assertIn("repeated period", bad.stderr)

    def test_regenerated_digest_is_insufficient(self):
        for key in (
            "spin",
            "slope",
            "U1",
            "binding",
            "period",
            "order",
            "left",
            "remote",
            "peak",
            "cos",
        ):
            row = ROWS[0]
            fake = witness(row["group"], row["inputs"], change(row["raw"], key))
            with self.subTest(key=key), self.assertRaises(ValueError):
                audit([fake, *ROWS[1:]])

    def test_uncovered_domain(self):
        for raw in (
            SLAB.split("lift ")[0],
            SLAB.replace("slab 1 8", "slab 1 9"),
            change(SLAB, "r2"),
            change(SLAB, "lift"),
            change(SLAB, "clear"),
            change(SLAB, "large", "2 0 0 0"),
            change(SLAB, "J11", "ff 0 0 0"),
        ):
            with self.assertRaises(ValueError):
                verify(raw)

    def test_singular_preconditioner(self):
        s = SLAB
        for j in range(4):
            s = change(s, "C0" + str(j))
        with self.assertRaises(ValueError):
            verify(s)

    def test_incompatible_winding(self):
        row = ROWS[8]
        p, n = row["inputs"][:2]
        self.assertEqual((p, n), (256, 1))
        data = inspect(row["raw"], row["inputs"])
        link(p, n, data)
        for other in ((256, -1), (255, 1), (512, 1)):
            with self.assertRaises(ValueError):
                link(*other, data)

    def test_order_and_repeat(self):
        with self.assertRaises(ValueError):
            audit(ROWS[:-1])
        with self.assertRaises(ValueError):
            audit([ROWS[1], ROWS[0], *ROWS[2:]])
        table, tests = audit(ROWS)
        self.assertEqual(len(table), 30)
        self.assertEqual(
            [(r["p"], r["n"]) for r in tests if r["prespecified"] and r["passed"]], TEST
        )
        for r in table:
            if abs(r["n"]) * 256 <= r["p"]:
                self.assertLess(Fraction(r["thickness_hi"]), 6 * Fraction(r["n"], r["p"]) ** 2)

    def test_count_by_divisors(self):
        info = count(10000)
        top = info["pmax"]
        # Subtract multiples of primitive pairs by their common divisor.
        primitive = {}
        for n in range(1, top // 256 + 1):
            for bound in range(256 * n, top + 1):
                primitive[bound, n] = (
                    bound
                    - 256 * n
                    + 1
                    - sum(primitive[bound // d, n // d] for d in range(2, n + 1) if n % d == 0)
                )
        N = sum(primitive[top, n] for n in range(1, top // 256 + 1))
        self.assertEqual((top, N), (5735, 39026))
        self.assertEqual((info["labelled_classes"], info["modulo_permutation"]), (6 * N, 2 * N))
        self.assertEqual(count(1)["positive_pairs"], 0)

    def test_thinner_annulus(self):
        self.assertEqual(count(10000, Fraction(6, 5735**2))["positive_pairs"], 1)
        self.assertEqual(count(10000, Fraction(6, 5735**2 + 1))["positive_pairs"], 0)
        for cap in (Fraction(1, 1000000), Fraction(1, 300000), Fraction(1, 60000)):
            actual = count(10000, cap)
            from math import gcd

            expected = sum(
                gcd(p, n) == 1 and 6 * n * n <= cap * p * p
                for p in range(1, 5736)
                for n in range(1, p // 256 + 1)
            )
            self.assertEqual(actual["positive_pairs"], expected)
        with self.assertRaises(ValueError):
            count(1000, Fraction(0))

    def test_cartesian_record(self):
        rows = json.loads((FOLDER / "cartesian.json").read_bytes())
        table, _ = audit(ROWS)
        for a, b in zip(rows, table, strict=True):
            self.assertEqual((a["p"], a["n"]), (b["p"], b["n"]))
            self.assertLess(abs(Decimal(a["quarter_residual"])), Decimal("1e-24"))
            self.assertEqual(a["p"] <= 32, "full_residual" in a)
            if a["p"] <= 32:
                self.assertLess(abs(Decimal(a["full_residual"])), Decimal("1e-21"))
            self.assertLessEqual(Decimal(b["thickness_lo"]), Decimal(a["sampled_thickness"]))
            self.assertLessEqual(Decimal(a["sampled_thickness"]), Decimal(b["thickness_hi"]))


if __name__ == "__main__":
    unittest.main()
