"""Numerical response and weak-phase controls on small analytic profiles."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the native PXRD build",
)
class TestContrast(unittest.TestCase):
    @staticmethod
    def fake(h):
        from pxrd.refit.flexible import Flexible

        grid = Flexible(np.ones(8501), None, separate=True)
        grid.peaks[1] = np.array([[20.0, 0.5], [30.5, 1], [40.0, 0.8], [64.4, 0.25], [78.107, 0.5]])
        grid.peaks[2] = np.array(
            [[20.5, 0.5], [34.9, 1], [40.04, 0.8], [65.4, 0.25], [82.098, 0.5]]
        )
        y = np.array([0.97, 0.07]) @ grid.design((1, 2), h) + 0.045
        scan = Flexible(y, None, separate=True)
        scan.peaks = grid.peaks
        scan.counts = 20000
        return scan

    def test_joint_calibration(self):
        from pxrd.refit.flexible import Response

        for split in [False, True]:
            h = Response(split, 0.071 if split else 0.18, 0.31, 0.63 if split else 0.65, 0.00146)
            scan = self.fake(h)
            initial = Response(h.split, h.width * 1.064)
            best = scan.polish((1, 2), initial, steps=5)
            self.assertLess(best.dev, 1)
            self.assertAlmostEqual(best.shape.width, h.width, places=4)
            self.assertAlmostEqual(best.shape.alpha, h.alpha, places=4)
            self.assertAlmostEqual(best.shape.zero, h.zero, delta=1.0e-5)
            self.assertLess(abs(best.shape.eta - h.eta), 0.001)

    def test_cutoff_per_emission(self):
        from pxrd.refit.flexible import angular
        from pxrd.refit.spectral import WAVES

        lines = np.array([[30.0, 1.0], [89.98, 0.7], [90.04, 0.5]])
        one, two = [angular(lines, wavelength, True) for wavelength in WAVES]
        self.assertEqual(len(one), 3)
        self.assertEqual(len(two), 1)
        self.assertLess(one[0, 0], two[0, 0])
        self.assertLess(two[0, 1], one[0, 1])
        self.assertEqual(len(angular(lines, WAVES[1], False)), 2)
        np.testing.assert_allclose(lines[:, 1], [1.0, 0.7, 0.5])

    def test_filtered_projection_and_weak_phase(self):
        from pxrd.common import GRID
        from pxrd.refit.contrast import backproject, innovations, needs_check, parents
        from pxrd.refit.flexible import Flexible, Response

        h = Response(True, 0.071, 0.31, 0.63, 0.00146)
        fake = Flexible(np.ones(8501), None)
        fake.peaks[7] = np.array([[45.0, 1.0]])
        y = fake.design([7], h)[0]
        bg = backproject(y, h)
        self.assertAlmostEqual(GRID[bg[0].argmax()], 45.0, places=5)
        s = self.fake(h)
        result = s.fit((1, 2), h)
        kept, mean = next(parents(s, result))
        self.assertEqual(kept, (1,))
        score = innovations(s, mean, h)
        self.assertEqual(score.shape, (3, len(GRID)))
        self.assertTrue((score.max(axis=1) > 0).all())
        self.assertLess(abs(GRID[score[0].argmax()] - 34.9), 0.03)
        self.assertFalse(needs_check({"metric_row": 2}))

    def test_prior_stays_finite_on_noise(self):
        from pxrd.refit.flexible import Flexible, Response, prior

        scan = Flexible(np.ones(8501), None)
        scan.peaks[1] = np.array([[20.0, 1.0]])
        initial = Response(False, 0.15)
        fitted = scan.polish((1,), initial)
        self.assertTrue(np.isfinite(fitted.dev))
        self.assertAlmostEqual(prior(fitted.shape), 0)
        self.assertFalse(fitted.active)
