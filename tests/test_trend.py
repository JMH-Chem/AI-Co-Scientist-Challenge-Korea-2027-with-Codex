"""Check the background integral against a full covariance on a short trace."""

import unittest

import numpy as np
from scipy.optimize import nnls

from pxrd.refit.trend import SCALES, Trend, curvature


class TrendTest(unittest.TestCase):
    def test_curvature(self):
        k = curvature(9, 4)
        np.testing.assert_allclose(k.sum(axis=0), 0.5 * np.linspace(0, 4, 9) ** 2)
        np.testing.assert_allclose(k[2], [0, 0, 0, 0, 0, 0.125, 0.5, 1.0, 1.5])
        self.assertFalse(k.flags.writeable)

    def test_dense_likelihood(self):
        x = np.linspace(0, 1, 101)
        design = np.vstack([np.exp(-((x - c) ** 2) / 0.0001) for c in (0.2, 0.76)])
        y = np.array([0.71, 0.024]) @ design + 0.067 + 0.09 * x**2
        w = 200 / y
        trend = Trend(y, w, 0.05, segments=5)
        cost, heights = trend.profile(design)
        # Explicit orthogonal complement, full covariance, Cholesky whitening.
        line = np.column_stack([np.ones_like(x), x])
        orth = np.linalg.qr(np.sqrt(w[:, None]) * line, mode="complete")[0][:, 2:]
        transform = orth.T * np.sqrt(w)
        for i, scale in enumerate(SCALES):
            z = transform @ curvature(len(x), 5).T * 0.05 * scale
            chol = np.linalg.cholesky(np.eye(len(x) - 2) + z @ z.T)
            white = np.linalg.solve(chol, transform)
            a, norm = nnls(white @ design.T, white @ y)
            np.testing.assert_allclose(a, heights[i], atol=1e-9)
            expected = norm**2 + 2 * np.log(np.diag(chol)).sum()
            self.assertAlmostEqual(cost[i], expected, places=7)
        self.assertIsNotNone(trend.mixture(design))
        self.assertLess(trend.mixture(design), trend.mixture(design[:1]))

    def test_scale_order_and_line_invariance(self):
        t = np.linspace(0, 1, 401)
        d = np.stack([np.exp(-(((t - c) / 0.01) ** 2)) for c in (0.2, 0.7)])
        y = np.array([0.7, 0.015]) @ d + 0.05 + 0.01 * np.sin(12 * t)
        w = 500 / y
        first = Trend(y, w, 0.05)
        other = Trend(100 * (y + t - 0.3), w / 1e4, 5)
        self.assertAlmostEqual(first.mixture(d), other.mixture(7 * d[::-1]), places=6)
        self.assertIsNone(Trend(0.1 - 0.01 * d[0], w, 0.05).mixture(d[:1]))

    def test_invalid(self):
        y = np.ones(101)
        for w, level in ((y, -1), (y, np.inf), (y[:-1], 1), (y * 0, 1)):
            with self.assertRaises(ValueError):
                Trend(y, w, level)
        with self.assertRaises(ValueError):
            curvature(5, 5)
        for p in [y, y[None, :50], np.zeros((1, len(y))), np.full((1, len(y)), np.nan)]:
            with self.assertRaises(ValueError):
                Trend(y, y, 1).profile(p)
