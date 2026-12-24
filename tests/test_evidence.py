import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires compiled PXRD extensions",
)
class TestIntegratedWeight(unittest.TestCase):
    @staticmethod
    def row(value):
        return dict.fromkeys(("likelihood", "flat", "weak", "weighted", "robust"), value)

    def test_singular_and_permuted_gram(self):
        from pxrd.refit.evidence import volume

        gram = np.array([[4, 6], [6, 9]])
        amplitudes = np.array([0.2, 0.7])
        values = volume(gram, amplitudes)
        self.assertTrue(np.isfinite(values).all())
        np.testing.assert_allclose(values, volume(gram[::-1, ::-1], amplitudes[::-1]))

    def test_equivalence_need_not_be_transitive(self):
        from pxrd.refit.evidence import choose

        # The central cell can match either endpoint. The endpoints cannot
        # match each other, and the strongest individual fit is the first one.
        rows = {(0,): self.row(0.0), (1,): self.row(-0.2), (2,): self.row(-0.3)}
        chosen = choose(rows, lambda a, b: abs(a[0] - b[0]) == 1)
        self.assertEqual(chosen["likelihood"], (0,))
        self.assertEqual(chosen["pooled"], (1,))
        self.assertEqual(chosen["uniform_groups"], (0,))

    def test_weak_duplicate_support_and_inactive_pass(self):
        from pxrd.refit.evidence import alternatives, choose

        rows = {(0,): self.row(0.0), (1,): self.row(-0.3), (2,): self.row(-0.4)}

        def match(a, b):
            return a[0] > 0 and b[0] > 0

        self.assertEqual(choose(rows, match)["pooled"], (1,))
        self.assertEqual(choose(rows, match, window=0.31)["pooled"], (0,))
        selected, n = alternatives(None, None, {}, {"contrast_wls": [37]}, 10)
        self.assertEqual(n, 0)
        self.assertEqual(set(selected.values()), {(37,)})
