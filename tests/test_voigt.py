"""Shared line-width tests without a public database or challenge observations."""

import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import voigt_profile

from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.profile import kernel as pseudo
from pxrd.refit.voigt import Convolution, contribution, evidence, kernel, parameters


class VoigtTest(unittest.TestCase):
    def test_limits_and_width(self):
        for width in (0.03, 0.09, 0.29):
            for eta in (0.0, 0.12, 0.26, 0.72, 1.0):
                sigma, gamma = parameters(width, eta)
                ratio = voigt_profile(width / 2, sigma, gamma) / voigt_profile(0, sigma, gamma)
                self.assertAlmostEqual(ratio, 0.5, places=9)
                table = kernel(width, eta, 0.01)
                self.assertFalse(table.flags.writeable)
                self.assertEqual(table[0, table.shape[1] // 2], 1)
                if eta in (0, 1):
                    np.testing.assert_allclose(table, pseudo(width, eta, 0.01), atol=1e-14)
        for pair in ((0, 0), (0.2, 1.01), (0.2, -0.01), (0.1, np.nan)):
            with self.assertRaises(ValueError):
                parameters(*pair)
        with self.assertRaises(ValueError):
            kernel(0.06, 0.15, 0)

    def test_convolution(self):
        sigma, gamma = parameters(0.1, 0.26)

        def direct(offset):
            return quad(
                lambda z: np.exp(-0.5 * (z / sigma) ** 2) / (gamma**2 + (offset - z) ** 2),
                -10 * sigma,
                10 * sigma,
                epsabs=1e-11,
            )[0]

        table = kernel(0.1, 0.26, 0.01)
        for index in (0, 4, 5, 9, 23):
            self.assertAlmostEqual(
                table[0, table.shape[1] // 2 + index], direct(index * 0.01) / direct(0), places=10
            )

    def test_likelihood(self):
        self.assertEqual(contribution(1000, 1000), 0.0)
        self.assertAlmostEqual(contribution(1000, 1004), 0.5 * np.log((1 + np.exp(-2)) / 2))
        self.assertTrue(np.isfinite(contribution(1e8, 0)))
        with self.assertRaises(ValueError):
            contribution(np.inf, 1)

    def test_response_preference(self):
        peaks = {
            4: np.array([[v, 1.0] for v in (8.021, 24.17, 38.21, 64.8, 86.4)]),
            5: np.array([[24.21, 1.0], [49.1, 0.75], [81.4, 0.7]]),
        }
        for split in (False, True):
            h = Response(split, 0.094, 0.26, 0.64, -0.001)
            for cls in (Convolution, Flexible):
                reference = cls(np.ones(8501), None)
                reference.peaks = peaks
                y = np.array([1.0, 0.16]) @ reference.design((4, 5), h) + 0.01
                scan = Flexible(y, None)
                scan.peaks = peaks
                scan.counts = 100000
                old = scan.design((4, 5), h)
                a, b = evidence(scan, h, [[4, 5], [5, 4]])
                np.testing.assert_array_equal(old, scan.design((4, 5), h))
                self.assertAlmostEqual(a, b, places=7)
                if cls is Convolution:
                    self.assertGreater(a, 2)
                else:
                    self.assertLess(a, -0.1)
