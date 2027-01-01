"""Numerical controls for the S2 shooter. Run build.sh first."""

import json
import unittest
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from s2shoot import MASSES, acceleration, inspect, residual, shoot, trial

BASE = Path(__file__).resolve().parents[3]
SEED = json.loads((BASE / "verification/arb_mass/examples/inputs/S2.json").read_bytes())
POINT = tuple(D(SEED[k]) for k in ("x", "y", "T"))


class Checks(unittest.TestCase):
    def test_label_order(self):
        self.assertEqual(tuple(SEED["masses"]), MASSES)
        data = inspect(POINT, 2, "middle")
        self.assertEqual(data["word"], "32121212121212123")
        self.assertLess(data["residual"], D("1e-16"))
        self.assertGreater(data["sampled_distance"], D("0.004"))
        events = [e for e in data["events"] if e["kind"] == "d-"]
        self.assertLess(abs(events[0]["t"] - POINT[2] / 4), D("1e-13"))

    def test_gradient(self):
        with localcontext() as ctx:
            ctx.prec = 70
            x, y, t = POINT
            obs = trial(x, y, t, profile="middle")
            for i, col in enumerate(
                (obs["dx"], obs["dy"], obs["state"][4:] + acceleration(obs["state"]))
            ):
                h = D("1e-10")

                def perturbed(k):
                    p = [x, y, t]
                    p[i] += k * h * (2 if i == 2 else 1)
                    return trial(*p, profile="middle", gradient=False)["state"]

                plus, minus = perturbed(1), perturbed(-1)
                for a, b, c in zip(plus, minus, col):
                    self.assertLess(abs((a - b) / (2 * h) - c) / max(abs(c), D(1)), D("1e-6"))

    def test_independent_steps(self):
        root, diag = shoot(*POINT, 2)
        self.assertLess(diag["flight"]["residual"], D("1e-45"))
        self.assertEqual(root["masses"], list(MASSES))
        follow = trial(*(root[k] for k in ("x", "y", "T")), profile="deep", gradient=False)
        self.assertLess(residual(follow), D("1e-45"))

    def test_modified_trial(self):
        from review import RECORDED, read, validate

        with localcontext() as ctx:
            ctx.prec = 100
            validate(read(RECORDED))
            for field, value in (
                ("plan_sha", "0" * 64),
                ("shift", "1e-6"),
                ("index", 4),
                ("zone", "gap"),
            ):
                data = read(RECORDED)
                data["runs"][0][field] = value
                with self.assertRaises(ValueError):
                    validate(data)
            data = read(RECORDED)
            data["refinements"]["14-positive-0"]["launch"]["masses"].reverse()
            with self.assertRaises(ValueError):
                validate(data)
            data = read(RECORDED)
            del data["refinements"]["14-negative-6"]["log"]["flight"]["events"][0]
            with self.assertRaises(ValueError):
                validate(data)
            data = read(RECORDED)
            data["runs"].pop()
            with self.assertRaises(ValueError):
                validate(data)

    def test_inputs(self):
        with self.assertRaises(ValueError):
            trial("nan", POINT[1], POINT[2])
        with self.assertRaises(ValueError):
            trial(POINT[0], -1, POINT[2])
        with self.assertRaises(ValueError):
            trial(*POINT, max_steps=2)
        with self.assertRaises(ValueError):
            shoot(*POINT, 3)
        with self.assertRaises(ValueError):
            shoot(*POINT, 2, initial="deep", final="float")


if __name__ == "__main__":
    unittest.main()
