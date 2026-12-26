import unittest

from pxrd.refit.depth_shift import summarize


class CountReportTest(unittest.TestCase):
    def test_same_total_different_errors(self):
        rows = [
            (1, 1, 1, None),
            (1, 2, 1, "correct"),
            (2, 2, 4, "replacement_loss"),
            (3, 1, 2, "absent"),
            (4, 2, 2, "count"),
        ]
        result = summarize(rows)
        self.assertEqual(result["samples"], 5)
        self.assertEqual(result["changes"], {"new_mismatch": 1, "fixed_count": 1, "still_wrong": 1})
        self.assertEqual(result["public_mismatch"], {"absent": 1, "count": 1, "correct": 1})
        self.assertEqual(result["final_mismatch"], {"absent": 1, "count": 1, "replacement_loss": 1})

    def test_impossible_transition(self):
        for row in [(1, 2, 2, "correct"), (2, 2, 0, "absent")]:
            with self.assertRaises(ValueError):
                summarize([row])
