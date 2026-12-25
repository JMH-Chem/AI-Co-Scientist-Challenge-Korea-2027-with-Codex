"""Review categories are fixed before any grading results are loaded."""

import unittest
from pathlib import Path
from unittest.mock import patch

from pxrd.refit.review import aggregate, category, evaluate, summary


class ReviewTest(unittest.TestCase):
    def test_priority(self):
        choices = dict(original=[2], balanced=[1], f=[1])
        level = dict(rows=[2], dev=8501, drop=[300], missing=0)
        log = dict(levels=[level])
        submitted = ["cifs/union_2.cif"]
        self.assertEqual(category(log, choices, submitted), "remaining")
        choices["f"] = [2]
        self.assertEqual(category(log, choices, submitted), "disagreement")
        level["drop"] = [299.9]
        self.assertEqual(category(log, choices, submitted), "weak")
        level["metric_row"] = 0
        self.assertEqual(category(log, choices, submitted), "difficult_fit")
        self.assertEqual(category(log, choices, ["cifs/indexed_000001.cif"]), "generated")
        with self.assertRaises(ValueError):
            category(log, choices, ["cifs/union_4.cif"])
        level["dev"] = float("nan")
        with self.assertRaises(ValueError):
            category(log, choices, submitted)

    def test_summary_is_aggregate(self):
        groups = {"case-a": "weak", "case-b": "generated", "case-c": "remaining"}
        prediction = {"case-a": ["m", "n"], "case-b": ["b", "c"], "case-c": ["d", "e", "f"]}
        expected = {"case-a": 1, "case-b": 2, "case-c": 3}
        flags = {"case-a": False, "case-b": False, "case-c": True}
        by_count = {str(i): dict(total=int(i < 4), correct=int(i == 3)) for i in range(1, 5)}
        result = dict(samples=flags, correct=1, total=3, by_phase_count=by_count)
        report = aggregate(groups, prediction, expected, result)
        self.assertNotIn("case-", str(report))
        self.assertEqual(report["confusion"][0], [0, 1, 0, 0])
        self.assertEqual(report["groups"]["weak"], dict(n=1, errors=1, wrong_count=1))
        self.assertEqual(report["groups"]["generated"]["wrong_count"], 0)
        self.assertEqual(summary(groups, "s"), summary(dict(reversed(groups.items())), "s"))
        with self.assertRaises(ValueError):
            aggregate(groups, {}, expected, result)

    def test_wrong_freeze_rejected_before_score_read(self):
        with (
            patch("pxrd.refit.review.assignments", return_value=({}, {"x": "weak"})),
            patch("pxrd.refit.review.read") as read,
        ):
            first = evaluate(Path("."), "j", "manifest")
            self.assertEqual(first["sizes"], {"weak": 1})
            with self.assertRaises(ValueError):
                evaluate(Path("."), "j", "manifest", Path("data"), "wrong", "dummy")
            read.assert_not_called()

    def test_variant_requires_its_own_frozen_prediction_and_result(self):
        root = Path("bank")
        with patch("pxrd.refit.review.check", return_value="other") as check:
            with self.assertRaisesRegex(ValueError, "manifest"):
                evaluate(root, "j", "digest", variant="reconsider")
            check.assert_called_once_with(root, "jreconsider", "jreconsider")
            with self.assertRaisesRegex(ValueError, "unregistered"):
                evaluate(root, "j", "digest", variant="../other")
        groups = {"sample": "generated"}
        frozen = summary(groups, "digest")["groups_sha256"]
        with (
            patch("pxrd.refit.review.assignments", return_value=({}, groups)),
            patch("pxrd.refit.review.digest", return_value="different") as digest,
            patch("pxrd.refit.review.read") as read,
        ):
            with self.assertRaisesRegex(ValueError, "grading"):
                evaluate(root, "x", "digest", Path("data"), frozen, "result", "reconsider")
            digest.assert_called_once_with(root / "xreconsider-results.json")
            read.assert_not_called()
