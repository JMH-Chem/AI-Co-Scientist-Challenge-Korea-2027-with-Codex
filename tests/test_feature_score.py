"""Exercise the frozen candidate check independently of the full public bank."""

import gzip
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import Mock, patch

from pxrd.search import feature_score as panel


def forecast():
    return {
        name: [
            [[[0, 1, 2], [1, 2, 3]], [1, 2, 3]],
            [[[1, 2, 3, 4]], [1, 2, 3, 4]],
        ]
        for name in panel.ARMS
    }


class Levels(unittest.TestCase):
    def test_all_ten_with_two_depths_and_valid_empty(self):
        self.assertEqual(len(panel.ARMS), 10)
        rows = forecast()
        rows["D0"][1] = [[], None]
        panel.check_levels(rows)
        truth = {(0, 1, 2), (1, 2, 3, 4)}.__contains__
        shallow = panel.metrics(3, rows, truth)
        deep = panel.metrics(4, rows, truth)
        self.assertEqual(shallow["B40"], dict(retained=1, top=0, empty=0))
        self.assertEqual(deep["B40"], dict(retained=1, top=1, empty=0))
        self.assertEqual(deep["D0"], dict(retained=0, top=0, empty=1))

    def test_malformed_or_missing_winner_and_candidates(self):
        for invalid in (
            [[[0, 1, 2]], [False, 1, 2]],
            [[[0, 1, 2]], [0, 3, 4]],
            [[], [0, 1, 2]],
            [[[0, 1, 2]], None],
            [[[0, 1, 2], [0, 1, 2]], [0, 1, 2]],
            [[[0, 1, i] for i in range(2, 43)], [0, 1, 2]],
        ):
            rows = forecast()
            rows["LOCAL40"][0] = invalid
            with self.assertRaises(ValueError):
                panel.check_levels(rows)
        for row in ([0, 2, 1], [0, 1], [-1, 1, 2], [0, 1, 1], [0, 1, panel.draw.BASE], [0, 1, 2.0]):
            rows = forecast()
            rows["D0"][0] = [[row], row]
            with self.assertRaisesRegex(ValueError, "public candidate"):
                panel.check_levels(rows)

    def test_prefix_frozen_and_arm_list_complete(self):
        for name in ("B40", "D40"):
            rows = forecast()
            rows[name][0][0].reverse()
            with self.assertRaisesRegex(ValueError, "prefix"):
                panel.check_levels(rows)
        rows.pop("U80")
        with self.assertRaisesRegex(ValueError, "policy"):
            panel.check_levels(rows)
        with self.assertRaises(ValueError):
            rows = forecast()
            rows["B40"].pop()
            panel.check_levels(rows)

    def test_seal_includes_order_and_total(self):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "pred.gz"

            def save(sid):
                with gzip.open(path, "wt") as out:
                    print(json.dumps([sid, forecast()]), file=out)
                return panel.digest(path)

            pin = save("features-0000")
            self.assertEqual(list(panel.sealed(path, pin, 1)), [forecast()])
            with self.assertRaisesRegex(ValueError, "incomplete"):
                list(panel.sealed(path, pin, 2))
            newer = save("features-0001")
            with self.assertRaisesRegex(ValueError, "unregistered"):
                list(panel.sealed(path, pin, 1))
            with self.assertRaisesRegex(ValueError, "observations"):
                list(panel.sealed(path, newer, 1))

    def test_formula_is_only_a_filter(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("create table systems(id integer primary key, formula text)")
            db.executemany("insert into systems(formula) values(?)", [(c,) for c in "ABCABDX"])
            matcher = Mock()
            matcher.fit.side_effect = lambda i, j: i == j or (i == 1 and j == 4)
            with patch.multiple(panel.audit, db=db, matcher=matcher, parse=int, create=True):
                ok = panel.matches((0, 1, 2))
                self.assertTrue(ok((0, 1, 2)))
                self.assertTrue(ok((1, 2, 3)))
                self.assertFalse(ok((0, 2, 4)))
                self.assertFalse(ok((0, 2, 3)))
                self.assertFalse(ok((0, 1, 5)))
                self.assertFalse(ok((0, 1)))
                self.assertEqual(matcher.fit.call_count, 5)
                with self.assertRaisesRegex(ValueError, "repeated"):
                    panel.matches((0, 3, 1))


class Primary(unittest.TestCase):
    def test_paired_gains_are_not_conditioned_on_rank(self):
        data = []
        for i in range(12):
            k = 3 if i % 2 else 4
            value = {
                name: dict(retained=int(i < 6 and name == "D40"), top=0, empty=0)
                for name in panel.ARMS
            }
            data.append((k, i < 2, value))
        rows = panel.summarize(data)
        self.assertEqual(rows["weak"]["n"], 2)
        self.assertEqual(rows["other"]["totals"]["D40"]["retained"], 4)
        self.assertEqual(rows["all"]["top"]["D40-D0"], dict(gain=0, loss=0))
        result = panel.primary(rows)
        self.assertEqual(result, panel.primary(rows))
        self.assertEqual(result["points"], 50)
        self.assertEqual(result["p"], 2 / 64)
        self.assertEqual([result["gain"], result["loss"]], [6, 0])
        self.assertLess(result["interval"][0], 50)
        self.assertGreater(result["interval"][1], 50)
        rows["all"]["n"] = 11
        with self.assertRaisesRegex(ValueError, "strata"):
            panel.primary(rows)

    def test_ties_and_round_trip_of_negative_differences(self):
        data = []
        for i in (3, 4):
            row = panel.metrics(i, forecast(), lambda x: True)
            data.append((i, True, row))
        self.assertEqual(panel.primary(panel.summarize(data))["interval"], [0, 0])
        self.assertEqual(panel.primary(panel.summarize(data))["p"], 1)
        for _, _, row in data:
            row["D40"] = dict(retained=0, top=0, empty=1)
        result = panel.primary(panel.summarize(data))
        self.assertEqual(result["loss"], 2)
        self.assertEqual(result["points"], -100)
        self.assertEqual(result["interval"], [-100, -100])
