"""The numerical comparison must use the original, unmodified pilot labels."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.search import pilot, pilot_cross


class PilotNumerics(unittest.TestCase):
    def test_pair_training_features_after_permutations(self):
        a = (
            np.array([[1, 2], [1, 3], [1, 4]]),
            np.array([1, 0, 0]),
            [2, 1],
            np.array([[4], [6], [4]]),
        )
        b = (a[0][[1, 0, 2]], a[1][[1, 0, 2]], [2, 1], a[3][[1, 0, 2]])
        b[0][1, 0] += 1
        report = pilot_cross.aligned(a, b)
        self.assertEqual(report["matched"], 3)
        self.assertEqual((report["shifted"], report["shifted_groups"]), (2, 1))
        self.assertEqual(report["by_column"], [1, 0])
        self.assertEqual(report["changed_labels"], 0)
        b[3][0] = b[3][1]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            pilot_cross.aligned(a, b)

    def test_logged_pool_has_the_same_order_and_labels(self):
        expected = pilot.train_case((2027, 0))
        recorded = list(pilot_cross.collect(0))
        for (x, y), (features, truth, rows) in zip(expected, recorded, strict=True):
            np.testing.assert_array_equal(features, x)
            np.testing.assert_array_equal(truth, y)
            self.assertEqual(np.asarray(rows).shape, (len(y), 4))
            self.assertTrue(all(row[-1] == -1 for row in rows))

    def test_outcomes_with_different_errors_are_not_net_gains(self):
        a = dict(selected=[1, 4], exact=True, retained=True)
        b = dict(selected=[3, 6], exact=False, retained=True)
        c = dict(selected=[3, 5], exact=False, retained=False)
        self.assertEqual(
            pilot_cross.differences([a, b, c], [b, c, a]),
            dict(gain=1, loss=1, selected=3, retained=2),
        )
        with self.assertRaisesRegex(ValueError, "unmatched"):
            pilot_cross.differences([a], [])

    def test_incomplete_matrix_cannot_be_used(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            np.savez(root / "current.npz", **dict.fromkeys(pilot_cross.FIELDS, np.ones(1)))
            with self.assertRaisesRegex(ValueError, "pilot training"):
                pilot_cross.matrix(root, "current")
