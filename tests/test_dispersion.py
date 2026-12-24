"""Check the marginal nuisance correction against a dense projected covariance."""

import unittest

import numpy as np

from pxrd.refit.dispersion import adjusted, gain


class DispersionTest(unittest.TestCase):
    def test_dense_projection(self):
        rng = np.random.default_rng(678)
        y = rng.normal(size=37)
        z = rng.normal(size=(8, len(y)))
        u = rng.normal(size=(5, len(y)))
        q, _ = np.linalg.qr(u.T, mode="complete")
        remaining = q[:, 5:]
        projected = y @ remaining
        basis = z @ remaining
        covariance = np.eye(len(projected)) + basis.T @ basis
        expected = 0.5 * (
            projected @ projected
            - projected @ np.linalg.solve(covariance, projected)
            - np.linalg.slogdet(covariance)[1]
        )
        self.assertAlmostEqual(gain(y, z, u), expected, places=10)
        self.assertAlmostEqual(gain(y, z, np.vstack([u, u[0]])), expected, places=10)
        self.assertAlmostEqual(gain(y + u[0], z, u), expected, places=10)
        self.assertAlmostEqual(gain(y, u, u), 0.0, places=10)

    def test_zero_and_invalid(self):
        x = np.array([1, 2, 3.0])
        self.assertEqual(gain(x, np.zeros((4, 3)), np.empty((0, 3))), 0)
        with self.assertRaises(ValueError):
            gain(x, x[None], np.zeros((2, 5)))
        with self.assertRaises(ValueError):
            gain(x * np.nan, x[None], np.empty((0, 3)))

    def test_saturating_bonus(self):
        rec = dict(groups=[[1], [2]], peers=[[0], [1]], base=[0.0, -2.0])
        self.assertEqual(adjusted(rec, [1.0, 1.0]), [1])
        self.assertEqual(adjusted(rec, [1.0, 90.0]), [2])
        self.assertEqual(adjusted(dict(rec, base=[0.0, -3.1]), [1.0, 90.0]), [1])
        with self.assertRaises(ValueError):
            adjusted(rec, [1.0])
