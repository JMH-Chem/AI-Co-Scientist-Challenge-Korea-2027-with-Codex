import json
import unittest

import numpy as np

from pxrd.refit import dependence as dep


class DependenceTest(unittest.TestCase):
    def test_transitive_and_self_repeats(self):
        a = dep.reduced((1, 8, 1))
        b = dep.reduced((8, 8, 1, 1, 1, 1))
        c = dep.reduced((1, 8))
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)
        groups, unique, repeated = dep.components([(a,), (c,), (b, c), (b"z", b"z")])
        self.assertEqual(groups, [[0, 1, 2], [3]])
        self.assertEqual((unique, repeated), (3, 2))

    def test_unequal_component_sizes(self):
        # If the singleton is drawn twice, the rate difference is -100.
        # If the triple is drawn twice, it is +100. One each yields +50.
        observed = dep.bootstrap(np.array([[1, -1], [3, 3]]))
        self.assertEqual(observed, [[-100, 50, 100]])
        self.assertEqual(dep.bootstrap(np.array([[1, 0]])), [None])

    def test_paired_resampling_and_omission(self):
        rows = [("secret1",)] * 3 + [("secret2",)]
        cols = {
            "A": np.array([False, False, False, True]),
            dep.BANDS: np.array([True, True, True, False]),
        }
        result = dep.aggregate(rows, cols)
        self.assertEqual(result["linked"]["phases"], [3, 0, 0, 0])
        self.assertEqual(result["singleton"]["hits"], {"A": 1, dep.BANDS: 0})
        self.assertEqual(result["sizes"], {1: 1, 3: 1})
        self.assertEqual(len(result["comparisons"]), 1)
        pair = result["comparisons"][0]
        self.assertEqual(pair["pair"], (dep.BANDS, "A"))
        self.assertEqual((pair["gain"], pair["loss"]), (3, 1))
        self.assertEqual((pair["positive"], pair["negative"], pair["tied"]), (1, 1, 0))
        self.assertEqual(pair["per_observation_pp"], 50)
        self.assertEqual(pair["per_component_pp"], 0)
        self.assertEqual(pair["excluding_one_pp"], [-100, 100])
        self.assertEqual(pair["component_bootstrap_pp"], [-100, 50, 100])
        self.assertFalse(pair["post_hoc"])
        self.assertNotIn("secret", json.dumps(result))
        self.assertIn(dep.PAIRS[0], result["skipped"])

    def test_one_component_and_ties(self):
        rows = [("a", "b"), ("b", "c")]
        v = np.array([False, True])
        result = dep.aggregate(rows, {"A": ~v, dep.BANDS: v, "other": np.ones(2, bool)})
        pair, extra = result["comparisons"]
        self.assertEqual(pair["tied"], 1)
        self.assertIsNone(pair["excluding_one_pp"])
        self.assertIsNone(pair["component_bootstrap_pp"])
        self.assertTrue(extra["post_hoc"])
        self.assertEqual(extra["pair"], ("other", dep.BANDS))
        self.assertEqual(result["singleton"]["n"], 0)
        self.assertEqual(result["linked"]["n"], 2)
        self.assertIsNone(dep.comparisons({dep.BANDS: 2, "other": 2, "A": 0})[-1])

    def test_individual_groups_identical_and_reproducible(self):
        rows = [(str(i),) for i in range(10)]
        v = np.arange(10) < 6
        cols = {"A": ~v, dep.BANDS: v}
        result = dep.aggregate(rows, cols, 100)
        pair = result["comparisons"][0]
        self.assertEqual(pair["sample_bootstrap_pp"], pair["component_bootstrap_pp"])
        self.assertEqual(result, dep.aggregate(rows[::-1], cols, 100))

    def test_reject_missing_or_invalid_inputs(self):
        for rows in ([], [()], [("",)], [("a",) * 5]):
            with self.assertRaises(ValueError):
                dep.components(rows)
        for groups in ([[0, 0]], [[1]], [[], [0, 1]]):
            with self.assertRaises(ValueError):
                dep.across_components(groups, np.zeros((2, 1), dtype=int))
        with self.assertRaises(ValueError):
            dep.across_components([[0, 1]], np.array([[0], [2]]))
        with self.assertRaises(ValueError):
            dep.aggregate([("a",)], {dep.BANDS: np.ones(2, bool)})
        with self.assertRaises(ValueError):
            dep.bootstrap(np.array([[1, -2]]))
        with self.assertRaises(ValueError):
            dep.comparisons({"A": 1})
