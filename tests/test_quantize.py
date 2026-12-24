import unittest

import numpy as np

from pxrd.refit.quantize import integer_scale


class TestQuantization(unittest.TestCase):
    def test_many_opportunities_for_roundoff(self):
        rng = np.random.default_rng(92387)
        for scale in (193, 37753, 1081472, 34563423, 55878017):
            raw = np.r_[0, scale, rng.integers(1, max(100, scale // 50), 8499)]
            y = (raw / scale).astype("f")
            self.assertEqual(integer_scale(y), scale)
            if scale > 50000:
                self.assertIsNone(integer_scale(y, limit=50000))

    def test_normalization_is_not_sufficient(self):
        rng = np.random.default_rng(831)
        analog = rng.random(8501)
        self.assertIsNone(integer_scale(analog / analog.max()))
        self.assertIsNone(integer_scale(np.r_[0, 1, 1]))
        self.assertIsNone(integer_scale(analog / 2))
        self.assertIsNone(integer_scale(np.linspace(0.5, 1, 8501)))
        with self.assertRaises(ValueError):
            integer_scale(np.linspace(0, 1, 200), limit=2**28)

    def test_exact_all_bins_and_simplest_scale(self):
        y = np.arange(101).astype("f") / 100
        self.assertEqual(integer_scale(y), 100)
        y[3] = np.nextafter(y[3], np.float32(1))
        self.assertIsNone(integer_scale(y, limit=100000))

    def test_revise_preserves_verified_counts_and_continuous_inputs(self):
        from pxrd.refit.quantize import revise

        y = np.arange(501) / 500
        self.assertEqual(revise(y, 734.2), 734.2)
        self.assertEqual(revise(y.astype("f"), 734.2), 500)
        self.assertEqual(revise(y.astype("f"), 1000), 1000)
        high = np.r_[np.arange(1000, 9000), 42230000]
        # The actual scale is unknown to the estimator.
        observed = (high / high[-1]).astype("f")
        n = revise(observed, 15633.84)
        self.assertEqual(n, high[-1])
        self.assertTrue(
            np.array_equal((np.rint(observed.astype(float) * n) / n).astype("f"), observed)
        )
