"""Synthetic recovery with a common cubic and nonnegative profile background."""

import unittest

import numpy as np
from scipy.optimize import nnls

from pxrd.refit.smooth import INTERVALS, basis, coefficients, profile, resolution


class SmoothBackground(unittest.TestCase):
    def test_basis(self):
        for k in INTERVALS:
            b = basis(601, k)
            self.assertEqual(b.shape, (k + 3, 601))
            self.assertGreaterEqual(b.min(), 0.0)
            np.testing.assert_allclose(b.sum(axis=0), 1)
            self.assertFalse(b.flags.writeable)
        with self.assertRaises(ValueError):
            basis(10, 8)

    def test_solve_nonnegative_constraints(self):
        rng = np.random.default_rng(2027)
        design = rng.normal(size=(160, 12))
        y = design @ rng.normal(size=12) + 0.005 * rng.normal(size=160)
        solution = coefficients(design.T @ design, design.T @ y)
        self.assertTrue(np.any(solution == 0))
        np.testing.assert_allclose(solution, nnls(design, y)[0], atol=1e-8)
        duplicate = np.column_stack([design, design[:, 1]])
        actual = coefficients(duplicate.T @ duplicate, duplicate.T @ y)
        np.testing.assert_allclose(duplicate @ actual, design @ solution, atol=1e-7)

    def test_recover_faint_line_and_background(self):
        z = np.linspace(0, 1, 2001)
        peaks = np.vstack([np.exp(-(((z - c) / 0.004) ** 2)) for c in (0.3, 0.58)])
        y = np.array([0.7, 0.017]) @ peaks + 0.05 + 0.07 * z**2
        old = np.maximum(y + 0.03, 0.001)
        losses = {}
        for k in INTERVALS:
            dev, amp = profile(y, 1200, peaks, old, k)
            self.assertLess(abs(dev), 1e-7)
            np.testing.assert_allclose(amp, [0.7, 0.017], atol=1e-8)
            losses[k] = dev
        self.assertEqual(resolution(losses, len(z)), 8)
        self.assertGreater(profile(y, 1200, peaks[:1], old, 16)[0], 10)

    def test_invalid_and_resolution(self):
        self.assertEqual(resolution({8: 200, 16: 50, 32: 40}, 8501), 16)
        for values in ({}, {8: np.inf}, {7: 1.0}):
            with self.assertRaises(ValueError):
                resolution(values, 8501)
        with self.assertRaises(ValueError):
            profile(np.ones(100), 10, np.zeros((1, 100)), np.ones(100), 8)
