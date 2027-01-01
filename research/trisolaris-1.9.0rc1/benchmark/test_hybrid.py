"""Offline controls for grid clipping, pairing, failure handling and checkpoints."""

import json
import random
import tempfile
import unittest
from decimal import Decimal as D
from pathlib import Path
from unittest.mock import patch

import hybrid
import race
import three_search as strip


class Search(unittest.TestCase):
    def setUp(self):
        self.box = hybrid.bounds(["0.5859375", "0.609375", "0.2109375", "0.66796875"])

    def test_site_selection(self):
        self.assertEqual(list(hybrid.tiles(self.box, 9)), list(strip.tiles(9)))
        self.assertEqual(list(hybrid.tiles(hybrid.bounds("0101"), 6)), list(race.tiles(6)))
        self.assertEqual(list(hybrid.axis(D("0.1875"), D("0.28125"), 6)), [5])
        self.assertEqual(list(hybrid.tiles(hybrid.bounds(["0.9", "1", "0.9", "1"]), 10)), [])

    def test_merger(self):
        r = random.Random(194)
        grid = {}
        for pts in strip.tiles(9):
            for i, j in pts:
                grid[i, j] = dict(
                    events=[[2, r.random()], [3, r.random()]], valley=[[2.01, r.random()]]
                )
        for pts in hybrid.tiles(self.box, 9):
            self.assertEqual(
                hybrid.select(pts, grid, 9), strip.proposals(pts, grid, 9, "hybrid", set())
            )

    def test_fallback(self):
        req = dict(peak=3, fallback=dict(peak=0))
        with patch.object(
            hybrid,
            "attempt",
            side_effect=[
                dict(status="pass", root=dict(vx="0.7", vy="0.4")),
                dict(status="reject", reason="capacity"),
            ],
        ):
            result = hybrid.solve(req, self.box)
            self.assertEqual(
                result,
                dict(
                    status="reject",
                    reason="capacity",
                    route=0,
                    first_rejection="outside_region",
                ),
            )

    def test_resume(self):
        def scan(item):
            i, j, k, _ = item
            return dict(i=i, j=j, level=k, events=[], valley=[[3, 1]])

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(hybrid, "scan", side_effect=scan) as spy,
            patch.object(hybrid, "engine"),
            patch.object(hybrid, "digest", return_value="fixed"),
        ):
            out = Path(tmp) / "run"
            a = hybrid.search(out, self.box, 9, 2, 1, False)
            self.assertFalse(a["complete"])
            b = hybrid.search(out, self.box, 9, 1, None, True)
            self.assertTrue(b["complete"])
            self.assertEqual(spy.call_count, 231)
            self.assertEqual(hybrid.search(out, self.box, 9, 1, None, True)["new_tiles"], 0)
            self.assertEqual(spy.call_count, 231)
            with self.assertRaisesRegex(ValueError, "Changed grid"):
                hybrid.search(out, self.box, 10, 1, None, True)
            first = out / "tiles" / "0000000.json"
            data = json.loads(first.read_bytes())
            data["data"]["cells"][0]["j"] = 0
            first.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "Changed tile content"):
                hybrid.search(out, self.box, 9, 1, None, True)

    def test_invalid_rectangle(self):
        for v in (["0", "0", "0", "1"], ["nan", "1", "0", "1"], ["0", "1", "0.9", "0.2"]):
            with self.assertRaises(ValueError):
                hybrid.bounds(v)


if __name__ == "__main__":
    unittest.main()
