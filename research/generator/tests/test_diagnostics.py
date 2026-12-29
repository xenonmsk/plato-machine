"""Independent checks on analytic motion, free fall and multiple shooting."""

import cmath
import copy
import json
import math
import unittest

import numpy as np

from trisolaris import generate
from trisolaris.diagnostics import euler_seed, prepare_candidate, verify_orbit

# Row 1 of the Hristov et al. (2025) free-fall and Euler tables.
BRAKE = dict(x="0.0026853656879186095", y="0.4205139234134632", T="1.7803915330283837")
EULER = dict(vx=0.793282993639679, vy=0.3970703737707815, T=280.84466196525096)

# Equilateral triangle of circumradius one. Its acceleration at q is -q/sqrt(3).
OMEGA = 3 ** (-0.25)
PERIOD = 2 * math.pi / OMEGA


def circular(t):
    z = [cmath.exp(1j * (OMEGA * t + 2 * math.pi * i / 3)) for i in range(3)]
    return dict(
        t=t, q=[[p.real, p.imag] for p in z], v=[[-OMEGA * p.imag, OMEGA * p.real] for p in z]
    )


class DiagnosticTests(unittest.TestCase):
    def test_full_labelled_return(self):
        first = circular(0)
        state = dict(q0=first["q"], v0=first["v"], T=PERIOD)
        report = verify_orbit(state)
        self.assertTrue(report["passed"], report)
        self.assertEqual(report["closure"], "labelled_return")
        self.assertAlmostEqual(report["energy"], -math.sqrt(3) / 2)
        self.assertAlmostEqual(report["sampled_clearance"], math.sqrt(3))
        self.assertNotIn("shapes", report)
        # One third of a turn permutes the labels but preserves the triangle.
        short = verify_orbit(dict(state, T=PERIOD / 3))
        self.assertFalse(short["passed"])
        self.assertIn("position_error", short["reasons"])
        repeated = verify_orbit(dict(state, T=2 * PERIOD))
        self.assertTrue(repeated["passed"], repeated)
        self.assertIn(2, repeated["possible_subperiods"])
        self.assertIn("possible_repetition", repeated["warnings"])
        with self.assertRaises(ValueError):
            prepare_candidate(state)

    def test_nonuniform_samples(self):
        samples = [circular(PERIOD * f) for f in [0, 0.12, 0.4, 0.75, 1]]
        record = dict(samples=samples, T=PERIOD)
        report = verify_orbit(record)
        self.assertTrue(report["passed"], report)
        self.assertEqual(report["flights"], 4)
        samples[2]["q"][0][0] += 0.001
        self.assertIn("position_error", verify_orbit(record)["reasons"])
        samples[2]["t"] = samples[1]["t"]
        self.assertIn("invalid_sample_times", verify_orbit(record)["reasons"])

    def test_final_sample_invariants(self):
        first, last = circular(0), circular(PERIOD)
        last["v"][0][1] += 2e-7
        report = verify_orbit(dict(samples=[first, last], T=PERIOD))
        self.assertFalse(report["passed"])
        self.assertLess(report["velocity_error"], 3e-7)
        for field in ("energy_error", "angular_momentum_error", "momentum_error"):
            self.assertIn(field, report["reasons"])
            self.assertGreater(report[field], 1e-7)
        self.assertAlmostEqual(
            report["energy_error"], (OMEGA * 2e-7 + 2e-14) / (math.sqrt(3) / 2), delta=1e-12
        )

        last = circular(PERIOD)
        last["q"][0][0] -= 2e-7
        report = verify_orbit(dict(samples=[first, last], T=PERIOD))
        self.assertIn("centre_of_mass_error", report["reasons"])
        self.assertLess(report["sampled_clearance"], math.sqrt(3) - 1e-7)
        last["q"][0] = last["q"][1]
        self.assertIn(
            "collision", verify_orbit(dict(samples=[first, last], T=PERIOD))["reasons"]
        )

    def test_mode_specific_fields(self):
        first = circular(0)
        invalid = [
            dict(BRAKE, mass=[1, 1, 2]),
            dict(BRAKE, diagnostics={}),
            dict(EULER, ell=1),
            dict(T=PERIOD, q0=first["q"], vo=first["v"]),
            dict(T=PERIOD, samples=[first, dict(circular(PERIOD), velocity=[])]),
            dict(T=PERIOD, samples=[dict(first, mass=2), circular(PERIOD)]),
        ]
        for record in invalid:
            with self.subTest(record=record):
                report = verify_orbit(record)
                self.assertFalse(report["passed"])
                self.assertNotIn("evaluations", report)

    def test_conversion_drops_untrusted_metadata(self):
        candidate = prepare_candidate(dict(EULER, id="example"))
        for fields in (
            dict(verified=True),
            dict(certificate="invalid"),
            dict(status="verified"),
        ):
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                prepare_candidate(dict(candidate, **fields))
        candidate.update(
            normalization={"invented": True},
            diagnostics={"verified": True},
            seed={"certificate": "invalid"},
        )
        out = prepare_candidate(candidate)
        self.assertEqual(out["id"], "example")
        self.assertEqual(out["status"], "numerical")
        self.assertFalse({"normalization", "diagnostics", "seed"} & out.keys())
        self.assertTrue(verify_orbit(out)["passed"])

    def test_two_brakes_and_scale(self):
        data = dict(BRAKE)
        data["T_free"] = data.pop("T")
        direct = verify_orbit(data)
        self.assertTrue(direct["passed"], direct)
        self.assertEqual(direct["closure"], "half_brake")
        self.assertAlmostEqual(direct["T_star"], 14.571737413553345)
        x, y = float(data["x"]), float(data["y"])
        q = np.array([[-0.5, 0], [0.5, 0], [x, y]])
        scaled = verify_orbit(dict(q0=(q * 4 + [3, -1]).tolist(), T=float(data["T_free"]) * 8))
        self.assertTrue(scaled["passed"], scaled)
        self.assertAlmostEqual(scaled["T_star"], direct["T_star"])
        self.assertAlmostEqual(scaled["energy"] * 4, direct["energy"])
        np.testing.assert_allclose(scaled["shapes"], direct["shapes"], atol=1e-8)
        drift = verify_orbit(dict(data, T_free=1.8))
        self.assertIn("brake_speed", drift["reasons"])
        self.assertFalse(drift["passed"])

    def test_conversion(self):
        seed = euler_seed(dict(BRAKE, id="example"))
        self.assertEqual(seed["id"], "example")
        for key, value in EULER.items():
            self.assertAlmostEqual(seed[key], value, places=7)
        check = verify_orbit(seed)
        self.assertTrue(check["passed"], check)
        self.assertEqual(check["closure"], "quarter_brake")
        for source in (BRAKE, EULER):
            with self.subTest(source=source):
                candidate = prepare_candidate(source)
                self.assertEqual(candidate["m"], 1)
                self.assertEqual(candidate["status"], "numerical")
                report = verify_orbit(candidate)
                self.assertTrue(report["passed"], report)
                self.assertAlmostEqual(check["T_star"], report["T_star"])
                self.assertEqual(len(report["syzygy"]), 10)
        with self.assertRaises(ValueError):
            euler_seed(dict(BRAKE, T=1.6))

    def test_frame_metadata_and_external_arcs(self):
        candidate = prepare_candidate(BRAKE)
        frame = candidate["normalization"]
        q = [-0.5, 0.5, complex(float(BRAKE["x"]), float(BRAKE["y"]))]
        centre = complex(*frame["centre"])
        scale = frame["length_factor"] * complex(*frame["rotation"])
        expected = [scale * (q[i - 1] - centre) for i in frame["body_order"]]
        initial = [complex(float(x), float(y)) for x, y in candidate["q0"]]
        np.testing.assert_allclose(initial, expected, atol=1e-12, rtol=0)

        # Use an external frame and only the minimum shooting fields.
        external = dict(
            arcs=candidate["arcs"],
            T_free=candidate["T"],
            energy=candidate["energy"],
            T_star=candidate["Ts"],
        )
        for key in ("q0", "q_stop"):
            external[key] = [[2 - float(y), 9 + float(x)] for x, y in candidate[key]]
        restored = prepare_candidate(external)
        self.assertEqual(restored["m"], 1)
        self.assertTrue(verify_orbit(restored)["passed"])
        for key in ("q0", "q_stop"):
            np.testing.assert_allclose(
                np.array(restored[key], float),
                np.array(candidate[key], float),
                atol=1e-8,
                rtol=0,
            )

    def test_sampled_brakes_and_opposite_labels(self):
        candidate = prepare_candidate(EULER)
        samples = [
            dict(t=t, q=candidate[key], v=candidate["velocities_at_both"])
            for t, key in ((0, "q0"), (EULER["T"] / 2, "q_stop"))
        ]
        report = verify_orbit(dict(T=EULER["T"], samples=samples))
        self.assertTrue(report["passed"], report)
        prepared = prepare_candidate(dict(T=EULER["T"], samples=samples))
        self.assertAlmostEqual(float(prepared["Ts"]), report["T_star"])
        wrong = copy.deepcopy(candidate)
        wrong["q_stop"][0], wrong["q_stop"][1] = wrong["q_stop"][1], wrong["q_stop"][0]
        self.assertIn("position_error", verify_orbit(wrong)["reasons"])
        wrong = dict(candidate, syzygy="1")
        self.assertIn("syzygy_mismatch", verify_orbit(wrong)["reasons"])

    def test_actual_multishooting_joints(self):
        candidate = generate(9, 5)
        report = verify_orbit(candidate)
        self.assertTrue(report["passed"], report)
        self.assertEqual(report["syzygy"], candidate["syzygy"])
        self.assertLess(report["velocity_error"], 1e-8)
        self.assertEqual(report["flights"], 18)
        self.assertEqual(len(report["shapes"]), 2)
        # Keep the total period, energy and both input triangles unchanged.
        candidate["arcs"][3][4] += 0.001
        candidate["arcs"][3][5] -= 0.001
        bad = verify_orbit(candidate)
        self.assertFalse(bad["passed"])
        self.assertIn("velocity_error", bad["reasons"])

    def test_invalid_inputs_fail_closed(self):
        for record in [
            None,
            {},
            dict(BRAKE, T=True),
            dict(BRAKE, x="nan"),
            dict(BRAKE, T="inf"),
            dict(BRAKE, T=1e-13),
            dict(BRAKE, masses=[1, 1, 2]),
            dict(BRAKE, G=2),
            dict(BRAKE, x=0.5, y=0),
            dict(BRAKE, T_star=10),
            dict(BRAKE, energy=0),
            dict(BRAKE, vy=0),
            dict(EULER, vx=2),
            dict(q0=[[0, 1]], T=1),
            dict(q0=circular(0)["q"], v0=[[0.1, 0]] * 3, T=1),
            dict(samples=[{}, {}], T=1),
            dict(BRAKE, arcs=[]),
            dict(BRAKE, T_free=2),
        ]:
            with self.subTest(record=record):
                report = verify_orbit(record)
                json.dumps(report, allow_nan=False)
                self.assertFalse(report["passed"])
                self.assertTrue(report["reasons"])


if __name__ == "__main__":
    unittest.main()
