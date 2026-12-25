"""Full-curve scores and fixed proposal budgets for overlapping powder lines."""

import importlib.util
import unittest
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np


@unittest.skipUnless(
    all(importlib.util.find_spec("pxrd_" + s) for s in ("cpu", "response", "rings")),
    "requires native diffraction kernels",
)
class Overlap(unittest.TestCase):
    def test_doublet_projection_matches_fixed_cell_fit(self):
        from pxrd.prototypes import overlap
        from pxrd.refit.spectral import Instrument, Spectrum
        from pxrd.refit.strain import Conditional

        for split in (False, True):
            h = Instrument(split, 0.114, 0.37, 0.64)
            parent = np.array([[24.01, 0.9], [50.2, 0.25]])
            first = np.array([[24.03, 0.1], [50.01, 0.13], [50.06, 0.09], [64.0, 0.02]])
            second = np.array([[24.02, 0.3], [50.21, 0.07]])
            options = [first, second, parent]
            curves = np.stack([overlap.profile(p, h) for p in options])
            scan = Spectrum(curves[2] + curves[0] + 0.03, None, count_scale=5000)
            scan.peaks[2] = parent
            co = Conditional(scan, (2,), h)
            self.assertIsNotNone(co.q)
            raw = curves.copy()
            got = overlap.scores(co, curves)
            np.testing.assert_array_equal(curves, raw)
            expected = [co.gain(p, 0.0) for p in options]
            np.testing.assert_allclose(got[:, 0] ** 2, expected, atol=1e-7)
            self.assertEqual(got[:, 0].argmax(), 0)
            self.assertEqual(got[:, 1].argmax(), 0)
            self.assertAlmostEqual(got[0, 1], np.linalg.norm(co.resid / scan.full.root))

    def test_coincident_family_split_is_invariant(self):
        from pxrd.prototypes import overlap
        from pxrd.refit.spectral import Instrument, Spectrum
        from pxrd.refit.strain import Conditional

        shape = Instrument(True, 0.115)
        a = np.array([[26.7, 0.45], [68.0, 0.13]])
        b = np.array([[26.7, 0.1], [26.7, 0.35], [68.0, 0.13]])
        curves = np.stack([overlap.profile(p, shape) for p in (a, b)])
        np.testing.assert_allclose(*curves, atol=1e-12)
        co = Conditional(Spectrum(0.02 + curves[0], None), (), shape)
        got = overlap.scores(co, curves)
        np.testing.assert_allclose(*got, atol=1e-12)

    def test_filter_and_channel_budget(self):
        from pxrd.prototypes import overlap

        peaks = np.array([[22.1, 1.0]])
        co = SimpleNamespace(shape=None)
        trials = [
            (SimpleNamespace(plausible=lambda c: c > 0, vectors=lambda c: ()), i) for i in range(31)
        ]
        counter = iter(range(100))

        def rank(co, curves):
            x = np.array([next(counter) for c in curves])
            return np.column_stack((x, 100 - x))

        with (
            patch("pxrd_cpu.bragg", return_value=peaks),
            patch.object(overlap, "profile", return_value=np.zeros(1)),
            patch.object(overlap, "scores", side_effect=rank),
        ):
            choices = overlap.shortlist(co, trials)
        self.assertEqual([c for _, c in choices], [*range(30, 18, -1), *range(1, 13)])
        self.assertEqual(overlap.shortlist(co, []), [])
        with self.assertRaises(ValueError):
            overlap.shortlist(co, trials, limit=13)

    def test_reach_counts(self):
        from pxrd.prototypes.overlap_reach import record

        stats = Counter()
        record(stats, False, False, True, True)
        record(stats, True, True, True, False)
        record(stats, False, False, True, False)
        self.assertEqual(stats["broad"], 3)
        self.assertEqual(stats["overlap_other"], 1)
        self.assertEqual(stats["extra_other"], 1)
        self.assertEqual(stats["lost_other"], 0)
        with self.assertRaises(ValueError):
            record(stats, False, True, False, False)
