"""Controls for nonlinear section transport and the finite-period argument."""

import unittest
from fractions import Fraction as Q
from unittest.mock import patch

import bounds as b


class Daughter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        b.configure()
        cls.proof = b.inspect(b.SEED, b.read(b.ROOT))
        cls.text = b.RAW.read_text()
        _, cls.table = b.record(cls.text, b.WIDTH)

    def test_result(self):
        report = b.theorem(self.proof, self.text)
        self.assertEqual(report, b.read(b.RESULT))
        self.assertEqual(report["syzygies_before_next_possible_brake"], 142194936)
        self.assertEqual(
            Q(report["example_rest_launch"]["unit_edge_x"]) - Q(b.CENTER[0]), Q(2) ** -190
        )
        self.assertEqual(report["syzygies_each_direction"], 13600000000000)

    def test_omissions(self):
        for payload in (
            self.text.replace(" 170\n", " 169\n", 1),
            self.text.replace("U77 ", "U76 "),
            self.text.replace("success", ""),
        ):
            with self.assertRaises(ValueError):
                b.record(payload, b.WIDTH)

    def test_disconnected_section(self):
        for key in (
            "speed",
            "clearance",
            "mass2",
            "start1",
            "tube3",
            "time",
            "last_duration",
            "transverse",
            "U00",
        ):
            bad = dict(self.table, **{key: b.B(0)})
            with self.subTest(key=key), self.assertRaises(ValueError):
                b.derivative(self.proof, bad, b.WIDTH, b.B(2) ** -173)

    def test_too_large_box(self):
        with self.assertRaisesRegex(ValueError, "launch outside box"):
            b.derivative(self.proof, self.table, b.WIDTH, b.B(2) ** -170)

    def test_chord_bound(self):
        _, rotation = b.axes(self.proof)
        for j, f in enumerate(b.FRACTIONS):
            t = rotation[2 * j, 2 * j]
            with self.assertRaisesRegex(ValueError, "angle outside"):
                b.window(t, b.JUMP * 10, f)
            a, d = f[1]
            with self.assertRaisesRegex(ValueError, "Farey"):
                b.window(t, b.JUMP / 7, (f[0], (a + 1, d)))

    def test_precision_limit(self):
        # Too optimistic an error bound must be rejected, even with valid data.
        with (
            patch.object(b, "JUMP", Q(1, 10**14)),
            self.assertRaisesRegex(ValueError, "nonlinear bound"),
        ):
            b.theorem(self.proof, self.text)

    def test_inverse_lift(self):
        X, Y, _, m = b.sharp(self.proof)
        e = b.potential(X, Y, m)
        for signs in ((1, -1, 1, 1), (-1, 1, -1, -1)):
            scale = b.B(2) ** -190
            t = [
                b.P([x + scale * sign])
                for x, sign in zip((X, Y, b.B(0), b.B(0)), signs, strict=True)
            ]
            state = b.launch(t, e, m)
            u = b.chart(state, m)
            self.assertTrue(all(x[0].overlaps(y[0]) for x, y in zip(t, u, strict=True)))
            self.assertTrue(b.dot(state[:4], b.momentum(state[4:], m))[0].contains(0))


if __name__ == "__main__":
    unittest.main()
