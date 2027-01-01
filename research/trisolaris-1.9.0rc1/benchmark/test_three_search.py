"""Controls for the held-out velocity strip and the joint search."""

import random
import unittest
from decimal import Decimal
from unittest.mock import patch

import methods
import three_audit as check
import three_search as s


class Strip(unittest.TestCase):
    def test_boundaries(self):
        self.assertFalse(s.region(150 / 256, 0.37))
        self.assertFalse(s.region(Decimal("0.609375"), 0.37))
        self.assertFalse(s.region(0.6, 171 / 256))
        self.assertTrue(s.region(0.6, 0.6))
        for level in (9, 10, 11):
            tiles = list(s.tiles(level))
            self.assertEqual(
                len({p for tile in tiles for p in tile}),
                (2 * 2 ** (level - 8) - 1) * (39 * 2 ** (level - 8) - 1),
            )
            for tile, (pts, context) in zip(tiles, check.tiles(level), strict=True):
                self.assertEqual(tile, pts)
                self.assertEqual(context, {p for i, j in tile for p in s.stencil(i, j, level)})

    def test_select(self):
        r = random.Random(7165)
        for arm in s.ARMS:
            seen, verified = set(), set()
            for level in (9, 10):
                grid = {}
                for pts, cn in check.tiles(level):
                    for i, j in sorted(cn):

                        def sample():
                            return [r.uniform(2, 3), r.randrange(30) / 60]

                        grid.setdefault(
                            (i, j),
                            dict(
                                i=i,
                                j=j,
                                events=[sample() for _ in range(1 if arm == "sofia" else 3)],
                                valley=[sample()],
                            ),
                        )
                    self.assertEqual(
                        s.proposals(pts, grid, level, arm, seen),
                        check.candidates(arm, level, pts, grid, verified),
                    )

    def test_pair(self):
        def prop(t, k):
            return dict(i=0, j=1, time=t, speed=0.3, peak=k)

        a, b, base = prop(99, 1), prop(101, 2), prop(100, 0)
        queue = s.merge([b, a], [base])
        self.assertEqual(queue, [dict(a, fallback=base), b])
        self.assertEqual(len(s.merge([prop(103, 1)], [base])), 2)
        with patch.object(
            s,
            "solve",
            side_effect=[dict(status="reject", reason="rank"), dict(status="pass", route=0)],
        ) as op:
            self.assertEqual(
                s.attempt(queue[0]), dict(status="pass", route=0, first_rejection="rank")
            )
            self.assertEqual(op.call_count, 2)
        with patch.object(s, "solve", return_value=dict(status="pass", route=1)) as op:
            self.assertEqual(s.attempt(queue[0]), dict(status="pass", route=1))
            self.assertEqual(op.call_count, 1)

    def test_region_before_and_after(self):
        p = dict(x=0.6, y=0.45, time=12, peak=1)
        with (
            patch.object(s, "correct", return_value=([0.58, 0.45, 9], 4)),
            patch.object(s, "final") as polish,
        ):
            self.assertEqual(s.solve(p)["reason"], "outside_polish_reach")
            polish.assert_not_called()
        with (
            patch.object(s, "correct", return_value=([0.5859374, 0.45, 9], 4)),
            patch.object(s, "final", return_value={"vx": "0.5859375", "vy": "0.45"}),
        ):
            self.assertEqual(s.solve(p)["reason"], "outside_region")

    def test_native_combined(self):
        # Three previous-domain sites, none in the held-out strip.
        for cell in ((4, 6, 6), (1, 10, 6), (15, 8, 6)):
            a, b, h = [s.scan((*cell, k)) for k in s.ARMS]
            self.assertNotIn("error", h)
            for field in ("clearance", "steps"):
                self.assertEqual(h[field], b[field])
                self.assertEqual(h[field], a[field])
            self.assertEqual(h["valley"], a["events"])
            self.assertEqual(h["events"], b["events"])
        with self.assertRaises(methods.Rejected):
            methods.call(0.5, 0.3, 1.0, 4, True)


if __name__ == "__main__":
    unittest.main()
