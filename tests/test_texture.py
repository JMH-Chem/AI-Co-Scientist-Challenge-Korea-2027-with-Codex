"""Intensity uncertainty for phase ranking, without challenge data."""

import unittest

import numpy as np

from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.texture import LIMIT, directions, evidence, harmonics, relative, response, rings


class TextureTest(unittest.TestCase):
    def setUp(self):
        self.h = Response(True, 0.093, 0.26, 0.63, -0.004)
        self.lines = np.array([[8.221, 1], [37.15, 0.6], [49.615, 0.34], [86.21, 0.7]])
        self.normal = np.vstack((np.eye(3), [0, 1, 0]))
        self.raw = np.column_stack((self.lines, self.normal))

    def test_second_order_is_rotation_and_sign_invariant(self):
        rng = np.random.default_rng(6049)
        x = rng.normal(size=(37, 3))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        basis = harmonics(x)
        expected = (3 * (x @ x.T) ** 2 - 1) / 2
        np.testing.assert_allclose(harmonics(-x), basis, atol=1e-13)
        np.testing.assert_allclose(basis @ basis.T, expected, atol=1e-13)
        other = harmonics(x @ rotation)
        np.testing.assert_allclose(other @ other.T, expected, atol=1e-13)
        np.testing.assert_allclose(harmonics(np.eye(3)).sum(axis=0), 0, atol=1e-14)

    def test_coincident_cubic_reflections_cancel(self):
        raw = np.column_stack((np.full(3, 26.4), np.ones(3), np.eye(3)))
        np.testing.assert_allclose(directions(raw, self.h), 0, atol=1e-13)

    def test_shared_doublet_and_signed_derivative(self):
        for split in (True, False):
            h = self.h._replace(split=split)
            scan = Flexible(np.ones(8501), None)
            scan.peaks[3] = self.lines
            main = scan.design((3,), h)[0]
            np.testing.assert_allclose(response(self.lines, h), main, rtol=1e-12, atol=1e-14)
            parts = rings(self.lines, h)
            np.testing.assert_allclose(parts.sum(axis=0), main / main.max(), atol=1e-12)
            sample = directions(self.raw, h)
            for projected, d in zip(harmonics(self.normal).T, sample, strict=True):
                perturbed = self.lines.copy()
                perturbed[:, 1] *= 1 + 0.05 * projected
                derivative = (response(perturbed, h) - main) / (0.05 * main.max())
                np.testing.assert_allclose(derivative, d, atol=1e-12)

    def test_marginal_likelihood_prefers_true_aligned_fluctuations(self):
        nominal = response(self.lines, self.h)
        mode = directions(self.raw, self.h)
        gains = []
        for change in (0.0, 0.12):
            y = nominal / nominal.max() + change * mode[0] + 0.03
            scan = Flexible(y, None)
            scan.peaks[3] = self.lines
            scan.counts = 10000
            fit = scan.fit((3,), self.h)
            gains.append(relative(scan, fit, [mode]))
            aliases = evidence(scan, self.h, [(3,), (3,)], "rings")
            self.assertTrue(np.isfinite(aliases[0]))
            self.assertEqual(aliases[0], aliases[1])
        self.assertLess(gains[0], 0)
        self.assertGreater(gains[1], 1)

    def test_limit_and_invalid_inputs(self):
        grid = np.linspace(9, 87, LIMIT + 3)
        peaks = np.stack([grid, grid / grid.max()], axis=1)
        self.assertEqual(rings(peaks, self.h).shape, (LIMIT, 8501))
        for values in (np.zeros((2, 3)), np.eye(4), np.full((1, 3), np.nan)):
            with self.assertRaises(ValueError):
                harmonics(values)
        for values in (np.empty((0, 2)), self.raw, np.array([[7, -1]]), np.array([[30, 0]])):
            with self.assertRaises(ValueError):
                rings(values, self.h)
        with self.assertRaises(ValueError):
            directions(self.lines, self.h)
        with self.assertRaises(ValueError):
            evidence(None, None, [], "other")
