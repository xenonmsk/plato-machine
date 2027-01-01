"""Analytic controls for the optional symmetric-orbit numerical diagnostics."""

import importlib.util
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERIFY = ROOT / "verification"
HAS_KERNEL = (VERIFY / "build" / "variations").exists()


@unittest.skipUnless(importlib.util.find_spec("mpmath"), "Optional mpmath dependency")
class Variations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(VERIFY))
        try:
            import euler

            cls.solver = euler
        finally:
            sys.path.pop(0)

    def test_spectrum_and_neutral_modes(self):
        mp = self.solver.mp
        with mp.workdps(90):
            A = mp.eye(8)
            A[0, 0], A[1, 1] = mp.mpf(2), mp.mpf("0.5")
            A[2, 2] = A[3, 3] = 0
            A[2, 3], A[3, 2] = 1, -1
            values, kind, logrho, defect = self.solver.spectrum(A)
            self.assertEqual(kind, "hyperbolic-elliptic")
            self.assertLess(abs(logrho - mp.log(2)), mp.mpf("1e-70"))
            self.assertLess(defect, mp.mpf("1e-70"))
            self.assertLess(
                self.solver.compare_values(values, [mp.mpf(2), mp.mpf(".5"), mp.j, -mp.j]),
                mp.mpf("1e-65"),
            )
            with self.assertRaises(ValueError):
                self.solver.spectrum(mp.eye(8))

    @unittest.skipUnless(HAS_KERNEL, "Build the Euler kernels first")
    def test_radial_fall(self):
        mp = self.solver.mp
        with mp.workdps(90):
            a = mp.pi / 6
            time = (a + mp.cos(a) * mp.sin(a)) / mp.sqrt(mp.mpf("2.5"))
            x = mp.matrix([0, 0, time])
            m, _ = self.solver.flow(x, 38, 9, 0.105, 500)
            self.assertLess(abs(m[0, 0] + mp.mpf(".75")), mp.mpf("1e-32"))
            self.assertLess(abs(m[4, 0] - mp.sqrt(mp.mpf(5) / 6)), mp.mpf("1e-32"))
            _, _, form = self.solver.make_reversals()
            A = m[:, 1:]
            self.assertLess(self.solver.matrix_error(A.T * form * A - form), mp.mpf("1e-30"))

    @unittest.skipUnless(HAS_KERNEL, "Build the Euler kernels first")
    def test_tangent_columns(self):
        mp = self.solver.mp
        with mp.workdps(90):
            x = mp.matrix(["0.41", "0.32", "0.31"])
            h = mp.mpf("1e-16")
            a, _ = self.solver.flow(x, 51, 9, 0.11, 300)
            b, _ = self.solver.flow(x, 51, 3, 0.11, 300)
            for i in range(2):
                low, high = x.copy(), x.copy()
                low[i] -= h
                high[i] += h
                u, _ = self.solver.flow(low, 51, 1, 0.11, 300)
                v, _ = self.solver.flow(high, 51, 1, 0.11, 300)
                column = (v - u) / (2 * h)
                self.assertLess(mp.norm(column - b[:, 1 + i]), mp.mpf("1e-26"))
                self.assertLess(mp.norm(column - a[:, 5 + i] - a[:, 7 + i]), mp.mpf("1e-26"))


if __name__ == "__main__":
    unittest.main()
