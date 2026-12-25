"""Control membership, intensity dose, extra phase and blind ID structure."""

import unittest
from types import SimpleNamespace

import numpy as np

from pxrd.refit import weak_pairs as wp


class WeakPairsTests(unittest.TestCase):
    def setUp(self):
        self.block = [
            wp.Row(i, frozenset(e.split()), (i,))
            for i, e in enumerate(("Ti O", "Ti Ca", "O Fe", "Ca Si", "Al Ni"))
        ]

    def test_marker_changes_but_overall_element_count_does_not(self):
        for block in [self.block, self.block[:-1]]:
            backgrounds = wp.contexts(block)
            support = {
                key: set().union(*(r.elements for r in rows)) for key, rows in backgrounds.items()
            }
            target = block[0].elements
            self.assertEqual(target - support["shared"], set())
            self.assertEqual(target - support["unique"], {"O"})
            self.assertEqual(len(support["shared"]), len(support["unique"] | target))
            self.assertEqual(len(backgrounds["unique"]), len(block) - 2)
        with self.assertRaises(ValueError):
            wp.contexts([*self.block[:3], self.block[4]])

    def test_both_orders_and_no_repeated_source_rows(self):
        self.assertEqual(wp.layout(self.block, size=1), [self.block[:-1]])
        self.assertEqual(wp.layout(self.block, size=2), [])
        self.assertFalse(wp.can_use(self.block[1], set(), {(1,): wp.CAP}, []))

    def test_co_phases_and_noise_free_exposure_means(self):
        seen = []
        rng = SimpleNamespace(poisson=lambda y: seen.append(y) or y)
        curves = np.eye(5)
        height = np.array([1.0, 0.5, 0.45])
        actual = wp.exposures(rng, curves, height, np.full(5, 0.04), 100)
        self.assertEqual(wp.SIZE, 720)
        self.assertEqual(actual.shape, (9, 5))
        self.assertEqual(len(seen), 9)
        for i, (context, power) in enumerate(wp.CONDITIONS):
            expected = np.array([4 + power, 104, 4, 4, 49])
            expected[2 if context == "shared" else 3] += 50
            np.testing.assert_allclose(seen[i], expected)
            np.testing.assert_allclose(actual[i], expected / 104, rtol=1e-6)
        self.assertNotIn(("unique", 0), wp.CONDITIONS)

    def test_repeatable_independent_noise(self):
        inputs = (np.eye(4), np.array([1, 0.5]), np.full(4, 0.02), 10000)
        a = wp.exposures(np.random.default_rng(17), *inputs)
        b = wp.exposures(np.random.default_rng(17), *inputs)
        np.testing.assert_array_equal(a, b)
        self.assertEqual(len(np.unique(a[:, 3])), 9)
