"""Check response corrections on overlapping Bragg lines with no catalogue."""

import unittest
from unittest.mock import Mock

import numpy as np

from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.instrument import angular_modes, caglioti, evidence, profile


def observation(split, broaden):
    h = Response(split, 0.09 if split else 0.14)
    peaks = {
        4: np.array([[a, 1.0] for a in (12, 23, 35, 46, 71, 86)]),
        7: np.array([[a, 1.0] for a in (23.04, 47, 81)]),
    }
    shape = h._replace(width=h.width * 1.06)
    blank = Flexible(np.ones(8501), None)
    blank.peaks = peaks
    y = np.full(8501, 0.012)
    for weight, row in ((0.8, 4), (0.2, 7)):
        signal = np.zeros_like(y)
        for angle, intensity in peaks[row]:
            blank.peaks = {row: np.array([[angle, intensity]])}
            blank.cache.clear()
            factor = 1.0 + broaden * (np.tan(np.deg2rad(angle / 2)) - np.tan(np.pi / 8))
            signal += blank.design((row,), shape._replace(width=shape.width * factor))[0]
        y += weight * signal / signal.max()
    scan = Flexible(y, None)
    scan.peaks = peaks
    scan.counts = 50000
    return scan, h, shape


class InstrumentTest(unittest.TestCase):
    def test_derivative(self):
        angle = np.array([5.0, 45.0, 90.0])
        modes = angular_modes(angle, np.ones(3))
        self.assertEqual(modes.shape, (2, 3))
        np.testing.assert_allclose(modes[:, 1], 0, atol=1e-12)
        self.assertTrue(np.all(modes[:, 0] < 0) and np.all(modes[:, 2] > 0))
        for bad in ([], [np.inf], [180.0], [0], [[1]]):
            with self.assertRaises(ValueError):
                angular_modes(bad, np.ones_like(bad))

    def test_profile_shared(self):
        for split in (True, False):
            scan, start, h = observation(split, 0.0)
            self.assertGreater(evidence(scan, start, [[4, 7]], "profile")[0], 5.0)
            self.assertLess(evidence(scan, h, [[4, 7]], "profile")[0], 1e-5)
            fit = scan.fit((4, 7), start)
            with self.assertRaises(ValueError):
                profile(Mock(polish=Mock(return_value=scan.fit((4,), start))), fit)

    def test_angular_broadening(self):
        for split in (True, False):
            fixed, _, h = observation(split, 0)
            angled, _, _ = observation(split, 0.08)
            self.assertLess(caglioti(fixed, fixed.fit((4, 7), h)), 0)
            actual = evidence(angled, h, [[4, 7], [7, 4]], "caglioti")
            self.assertGreater(actual[0], 10)
            self.assertAlmostEqual(*actual, places=6)
