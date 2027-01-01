"""Checks for fixed-energy sections, symplectic jets and nonlinear normalization."""

import unittest

from flight import (
    RAYS,
    B,
    P,
    configure,
    dot,
    integrals,
    launch,
    momentum,
    potential,
)
from modes import IND, PAIRS, RM, TRIPLES, direct_check, eigen, twist


def rotations():
    H = [{t: B(0) for t in tuple((k,) for k in IND) + PAIRS + TRIPLES} for _ in IND]
    T = [[2, 3], [3, 7]]
    z = []
    for i, alpha in enumerate((B("1.107"), B("0.351"))):
        z.append(2 * (2 * alpha).cos())
        s, c = alpha.sin_cos()
        for row, j, value, derivative in (
            (i, i, c, -s),
            (i, i + 2, -s, -c),
            (i + 2, i, s, c),
            (i + 2, i + 2, c, -s),
        ):
            H[row][j,] = value
            for k in IND:
                H[row][tuple(sorted((j, k, k)))] += derivative * T[i][k % 2] / (2 * 256**2)
    A = RM([[H[i][j,] for j in IND] for i in IND])
    return A, H, z


class Checks(unittest.TestCase):
    def setUp(self):
        configure()

    def test_analytic_rotations(self):
        T, det, signs = twist(*rotations())
        for row, values in zip(T, ((4, 6), (6, 14)), strict=True):
            for x, y in zip(row, values, strict=True):
                self.assertTrue(x.contains(y) and x.rad() < B("1e-40"))
        self.assertTrue(det.contains(20) and all(s < 0 for s in signs))

    def test_quadratic_shear(self):
        # H' = S^{-1} H S, S(q,p) = (q+p²,p) in each mode.
        # The shear commutes with velocity reversal. It introduces
        # quadratics but leaves the full map's normal form invariant.
        A, H, z = rotations()
        for q in (0, 1):
            p = q + 2
            s, c = A[p, q], A[p, p]
            H[q][q, q] = -s * s
            H[q][q, p] = -2 * s * c
            H[q][p, p] = c - c * c
            H[p][p, p] = s
            H[q][q, p, p] -= 2 * s * s
            H[q][p, p, p] -= 2 * c * s
        T, d, _ = twist(A, H, z)
        full, d_full = direct_check(H, A, z)
        for m in (T, full):
            for row, expected in zip(m, ((4, 6), (6, 14)), strict=True):
                for x, y in zip(row, expected, strict=True):
                    self.assertTrue(x.contains(y) and x.rad() < B("1e-40"))
        self.assertTrue(d.contains(20) and d_full.contains(20))

    def test_drift(self):
        A, H, z = rotations()
        H[0][0, 0, 0] += 1
        with self.assertRaisesRegex(ValueError, "symplectic"):
            twist(A, H, z)

    def test_rejected_packet(self):
        import json

        from certify import HERE, ROOT, bind, decode, load, unique

        proof = load(ROOT)
        rows = json.loads((HERE / "flights.json").read_bytes(), object_pairs_hook=unique)[
            "full"
        ]
        for field, bad in [
            ("key", [1, 1, 1]),
            ("source", "not a digest"),
            ("steps", 0),
            ("coefficients", []),
            ("request", "unbound"),
        ]:
            altered = [dict(rows[0], **{field: bad})] + rows[1:]
            with self.assertRaises(ValueError):
                bind(decode(proof), altered, "full")

    def test_linear_resonance_bounds(self):
        from panel import SCALE, scan

        t = SCALE // 4
        self.assertEqual(scan([(t, t), (t, t)], 4)["through"], 1)
        self.assertLess(scan([(t, t), (SCALE // 7, SCALE // 7 + 1)], 4)["through"], 4)

    def test_bad_modes(self):
        A, H, z = rotations()
        with self.assertRaises(ValueError):
            eigen(A, z[::-1])
        with self.assertRaises(ValueError):
            eigen(A, [B(-2), B(2)])

    def test_launch(self):
        data = (B(1) / 8, B(1) / 4, B(2), [B(1), B(3) / 4, B(2) / 5])
        x, y, _, m = data
        for key in RAYS:
            s = list(map(lambda t: P(list(t)), zip(*launch(data, key), strict=True)))
            integrals(s[:4], s[4:], potential(x, y, m), m)
            D = dot(s[:4], momentum(s[4:], m))
            self.assertTrue(all(D[j].contains(0) for j in IND))


if __name__ == "__main__":
    unittest.main()
