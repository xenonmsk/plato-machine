"""Check budget decisions separately from expensive integrations."""

import unittest
from unittest.mock import patch

import hybrid


class Budget(unittest.TestCase):
    def test_no_suppression_before_threshold(self):
        g = [dict(peak=1, fallback=dict(peak=0)) for _ in range(24)]
        self.assertEqual(hybrid.retry_plan(g, dict(dry=7, paired=7), True), [True] * 24)
        self.assertEqual(hybrid.retry_plan(g, dict(dry=50, paired=7), False), [True] * 24)
        self.assertEqual(
            hybrid.retry_plan(g, dict(dry=8, paired=0), True),
            [True] + [False] * 7 + [True] + [False] * 7 + [True] + [False] * 7,
        )
        self.assertTrue(hybrid.retry_plan([{"peak": 0}], dict(dry=99, paired=10), True)[0])

    def test_retry_budget_does_not_change_primary_acceptance(self):
        p = dict(peak=1, fallback=dict(peak=0))
        with patch.object(
            hybrid, "attempt", return_value=dict(status="pass", root=dict(vx="0.4", vy="0.5"))
        ) as f:
            self.assertEqual(hybrid.solve(p, (0, 1, 0, 1), False)["status"], "pass")
            f.assert_called_once()
        with patch.object(
            hybrid, "attempt", return_value=dict(status="reject", reason="capacity")
        ) as f:
            self.assertTrue(hybrid.solve(p, (0, 1, 0, 1), False)["fallback_deferred"])
            f.assert_called_once()


if __name__ == "__main__":
    unittest.main()
