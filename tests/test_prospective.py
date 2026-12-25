import unittest
from unittest.mock import patch

import numpy as np

from pxrd.refit import transfer


class TransferTests(unittest.TestCase):
    def setUp(self):
        self.old = range(transfer.START, transfer.START + 32)
        self.new = range(transfer.END, transfer.END + 8)

    def draw(self):
        return transfer.layout(self.old, self.new, np.random.default_rng(26), 16)

    def test_reproducible_balanced_non_repeating_manifest(self):
        cases = self.draw()
        self.assertEqual(cases, self.draw())
        for n in range(1, 5):
            rows = [g for g in cases if len(g) == n]
            self.assertEqual(len(rows), 4)
            self.assertEqual(sum(max(g) >= transfer.END for g in rows), 2)
        flat = [r for g in cases for r in g]
        self.assertCountEqual(flat, list(self.old) + list(self.new))
        self.assertEqual(len(set(flat)), 40)

    def test_duplicate_old_row_or_invalid_transfer_is_rejected(self):
        for forbidden in [self.old[0], transfer.START - 1, transfer.TOTAL, False]:
            cases = self.draw()
            for rows in cases:
                if transfer.END in rows:
                    rows[rows.index(transfer.END)] = forbidden
            with self.assertRaises(ValueError):
                transfer.validate(cases, 16)

    def test_each_reference_requires_a_different_match(self):
        with patch("pxrd.refit.partial.match", side_effect=lambda a, b: a == b):
            self.assertTrue(transfer.match_ordered(["x", "y"], ["y", "x"]))
            self.assertFalse(transfer.match_ordered(["x", "x"], ["x", "y"]))
            self.assertFalse(transfer.match_ordered(["x"], ["x", "y"]))
