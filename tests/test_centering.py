"""Recover centered cells from independent parity-filtered powder positions."""

import importlib.util
import unittest
from collections import Counter

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings", "centering")),
    "requires native diffraction kernels",
)
class CenteringTest(unittest.TestCase):
    @staticmethod
    def reflections(center, edges):
        h, k, ell = np.indices((21, 21, 21), dtype=np.int32).reshape(3, -1)
        keep = {
            "I": (h + k + ell) % 2 == 0,
            "F": (h % 2 == k % 2) & (k % 2 == ell % 2),
            "A": (k + ell) % 2 == 0,
            "B": (h + ell) % 2 == 0,
            "C": (h + k) % 2 == 0,
        }[center]
        q = (1.54184 / 2) ** 2 * ((h / edges[0]) ** 2 + (k / edges[1]) ** 2 + (ell / edges[2]) ** 2)
        return np.sort(q[keep & (0.00189 <= q) & (q <= 0.5)])

    def test_five_translation_lattices(self):
        import pxrd_centering

        edges = np.array([4.973, 6.489, 8.141])
        for key in "IFABC":
            with self.subTest(key=key):
                positions = self.reflections(key, edges)
                w = np.linspace(1.0, 0.5, 17)
                data = np.column_stack([positions[:17], np.full(17, 1.0e-5), w])
                choices = pxrd_centering.index_centered(data, 12, key)
                self.assertGreater(len(choices), 0)
                np.testing.assert_allclose(choices[0, :3], edges, atol=1e-8)
                self.assertEqual(choices[0, 4], 17)
                self.assertEqual(choices[0, 5], len(positions))
                self.assertAlmostEqual(choices[0, 3], w.sum() / (len(positions) + 12) ** 0.24)

    def test_reject_invalid_data(self):
        import pxrd_centering

        obs = np.tile([0.23, 0.0001, 0.95], (6, 1))
        for center in "IFABC":
            self.assertEqual(pxrd_centering.index_centered(obs[:5], 12, center).shape, (0, 6))
        with self.assertRaisesRegex(ValueError, "centering"):
            pxrd_centering.index_centered(obs, 12, "P")
        with self.assertRaises(ValueError):
            pxrd_centering.index_centered(obs, 0, "F")
        obs[0, 0] = np.nan
        with self.assertRaises(ValueError):
            pxrd_centering.index_centered(obs, 12, "A")

    def test_remove_neighbors_of_incumbent_and_duplicates(self):
        from pxrd.prototypes import centering

        old = np.array([[4.0, 5, 6, 1.8, 7, 55]])
        rows = np.array(
            [
                [4.0, 5, 6.01, 1.7, 7, 55],
                [4.0, 5, 7.00, 1.2, 6, 62],
                [4.0, 5, 6.03, 1.4, 7, 59],
                [4.0, 5, 6.04, 1.5, 7, 60],
                [4.0, 5, 7.99, 1.1, 6, 69],
            ]
        )
        kept = centering.distinct(rows, old, 2)
        np.testing.assert_array_equal(kept, rows[[3, 1]])
        self.assertEqual(centering.distinct(rows[:1], old, 2).shape, (0, 6))

    def test_reach_is_incremental(self):
        from pxrd.prototypes.centering_reach import close, record

        stats = Counter()
        self.assertFalse(close(np.empty((0, 6)), np.array([4, 5, 6])))
        record(stats, False, True, True, False, True)
        record(stats, True, True, False, False, True)
        record(stats, True, False, False, True, True)
        self.assertEqual(stats["new_cell"], 1)
        self.assertEqual(stats["new_basis"], 2)
        self.assertEqual(stats["new_other"], 1)
