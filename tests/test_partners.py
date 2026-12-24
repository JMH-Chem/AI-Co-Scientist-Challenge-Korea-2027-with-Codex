"""Context similarity and chemical scope on a toy donor catalogue."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native scattering library")
class SharedPartners(unittest.TestCase):
    def test_context_identity_and_zero_counts(self):
        from pxrd.prototypes.partners import similarity

        groups = {(8, 22): 0, (8, 40): 1, (8, 12, 22): 2, (8, 12, 40): 3, (26, 40): 4}
        a = similarity(groups, np.array([1, 1, 4, 4, 0]))
        self.assertAlmostEqual(a[22, 40], 1)
        self.assertEqual(a[22, 8], 0)
        self.assertEqual(a[26, 26], 0)
        np.testing.assert_allclose(a, a.T)
        self.assertTrue(np.isfinite(a).all())
        b = similarity(groups, np.array([1, 1, 4, 4, 11]))
        self.assertGreater(b[22, 40], 0)
        self.assertLess(b[22, 40], 1)
        self.assertFalse(similarity({(8,): 0}, [1]).any())

    def test_supplement_does_not_repeat_restricted_substitution(self):
        from pxrd.prototypes.partners import similarity, substitutions
        from pxrd.prototypes.substitute import replacements

        groups = {(8, 40): 0, (8, 22): 1, (8, 26): 2, (6, 22): 3, (8, 25): 4}
        n = np.array([1, 1, 3, 2, 0])
        target = (8, 22)
        a = similarity(groups, n)
        additional = list(substitutions(target, groups, n, a))
        first = {(code, old, new) for code, old, new, _ in replacements(target, groups)}
        self.assertIn((0, 40, 22), first)
        self.assertTrue(additional)
        self.assertTrue(set(x[:3] for x in additional).isdisjoint(first))
        for code, old, new, cost in additional:
            self.assertGreater(n[code], 0)
            self.assertNotIn(old, target)
            self.assertIn(new, target)
            self.assertTrue(np.isfinite(cost))
        self.assertLessEqual(len(list(substitutions(target, groups, n, a, 1))), len(target))

    def test_interleaving_strata(self):
        from pxrd.refit.cohort import ordering

        classes = np.repeat(np.arange(6), [4, 5, 3, 3, 4, 6])
        ids = ordering(classes, np.random.default_rng(123))
        self.assertEqual(len(set(ids)), 15)
        for row in ids.reshape(-1, 5):
            self.assertEqual(set(classes[row]), set(range(1, 6)))
        with self.assertRaises(ValueError):
            ordering(np.arange(5), np.random.default_rng(123))


if __name__ == "__main__":
    unittest.main()
