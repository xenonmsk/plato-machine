"""Functional, adversarial and arithmetic controls for the Arb chain verifier."""

import copy
import gzip
import unittest
from pathlib import Path

from chain import chart, initial, launch, read, span, unspan
from evidence import check_stability, exact, inspect, rounding, separate
from flint import arb as A
from flint import arb_mat as Matrix
from flint import ctx
from linear import symplectic_form, trace_bounds
from prove import parse

ATLAS = Path(__file__).resolve().parents[2] / "atlas"


class Controls(unittest.TestCase):
    def setUp(self):
        ctx.prec = 352
        with (ATLAS / "candidates.jsonl").open("rb") as f:
            for raw in f:
                self.r = parse(raw)
                path = ATLAS / "proofs" / (self.r["id"] + ".json.gz")
                if path.exists():
                    self.proof = parse(gzip.decompress(path.read_bytes()))["witness"]
                    break
            else:
                self.fail("No example witness")

    def test_valid(self):
        q = inspect(self.proof, self.r)
        self.assertEqual(len(q["brakes"]), 2)
        self.assertGreater(q["steps"], 0)
        self.assertGreater(float(rounding(q["T_star"])), 0)

    def test_nonfinite(self):
        for name in ("q0", "q_stop", "velocities_at_both"):
            for bad in ("nan", "-inf", False, float("nan"), "1e1000000"):
                r = copy.deepcopy(self.r)
                r[name][2][1] = bad
                with self.assertRaises(ValueError):
                    inspect(self.proof, r)

    def test_boolean_parameters(self):
        for key, value in (
            ("masses", [1, 1, True]),
            ("G", True),
            ("m", True),
            ("T", True),
            ("status", "local_inclusion"),
        ):
            with self.assertRaises(ValueError):
                initial(dict(self.r, **{key: value}))

    def test_sparse_residual(self):
        from banded import residual

        a = Matrix([[2, 0, 1], [0, 2, 0], [1, 0, 3]])
        q, d = residual(a, Matrix([[0], [0], [0]]))
        self.assertTrue(q < A("1e-13") and d == 0)
        a[1, 1] = A("2 +/- 1.99")
        q, _ = residual(a, Matrix([[1], [1], [1]]))
        self.assertTrue(q > A("0.9"))

    def test_bad_witness(self):
        for key, value in (
            ("delta_upper", "1:0"),
            ("post_radius", "1:1"),
            ("energy", "1:-9"),
            ("T_star", ["1:0", "2:0"]),
        ):
            with self.assertRaises(ValueError):
                inspect(dict(self.proof, **{key: value}), self.r)
        r = copy.deepcopy(self.r)
        r["q0"][1][0] = "8.0"
        with self.assertRaises(ValueError):
            inspect(self.proof, r)

    def test_exact_pair(self):
        q = inspect(self.proof, self.r)
        with self.assertRaises(ValueError):
            separate(q, q)
        self.assertEqual(separate(q, dict(q, T_star=["2:0", "3:0"]))[0], "period")

    def test_dyadic_rounding(self):
        self.assertEqual(rounding(["1:-1", "1:-1"], 3), "0.500")
        self.assertEqual(rounding(["1:-1", "33:-6"], 4), "0.5")
        self.assertEqual(exact("5:-2"), 5 / 4)
        self.assertTrue(unspan(span(A("0.1"))).contains(A("0.1")))
        with self.assertRaises(ValueError):
            read("1:-100000000")

    def test_duplicate_fields(self):
        with self.assertRaises(ValueError):
            parse('{"T":1,"T":2}')
        with self.assertRaises(ValueError):
            parse('{"T":NaN}')

    def test_launch_and_fixed_energy(self):
        node = list(map(A, (-1, 1, "0.5", "0.25", 1, 1)))
        e = A("0.9375") - A("2.5")
        for side in (0, 1):
            nominal = launch(node, e, side)
            self.assertEqual(nominal[:4], [A(-1), A(0), A(1), A(0)])
            for x, y in zip(nominal[4:], ["1.5", "0.75"] * 2, strict=True):
                self.assertTrue(x.contains(A(y)))
            box = launch(node, e, side, A((1, -64)))
            for z, t in zip(nominal, box, strict=True):
                self.assertTrue(t.v.contains(z))
        with self.assertRaises(ValueError):
            chart([A(0)] * 8)

    def test_trace_control(self):
        # The free drift is symplectic in the kinetic metric. A pure
        # translation in time contributes only neutral multipliers.
        form, inv = symplectic_form()
        drift = Matrix(8, 8)
        for i in range(8):
            drift[i, i] = 1
            if i < 4:
                drift[i, i + 4] = 1
        self.assertTrue((inv * drift.transpose() * form * drift).trace().contains(8))
        positions = [[A(-1), A(0), A(1), A(0)] for _ in range(6)]
        for balanced in (True, False):
            t, u = trace_bounds([drift] * 6, positions, balanced)
            self.assertTrue(t.contains(8) and u.contains(8))
        valid = dict(stability=dict(trace=span(t), trace_square=span(u), result="inconclusive"))
        self.assertEqual(check_stability(valid), "inconclusive")
        valid["stability"]["result"] = "linearly_unstable"
        with self.assertRaises(ValueError):
            check_stability(valid)


if __name__ == "__main__":
    unittest.main()
