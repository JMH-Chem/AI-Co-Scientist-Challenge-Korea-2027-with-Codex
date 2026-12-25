"""Additional evidence must survive removal of the strongest contiguous interval."""

import unittest
from unittest.mock import patch

import numpy as np

from pxrd.prototypes.window import outside, propose, strong


class WindowTest(unittest.TestCase):
    def test_sliding(self):
        rng = np.random.default_rng(304)
        x = rng.normal(size=401)
        for n in (1, 10, 201, 400):
            best = max(sum(x[i : i + n]) for i in range(len(x) - n + 1))
            np.testing.assert_allclose(outside(x, n), (sum(x), sum(x) - best))
        x[:] = 0
        x[200], x[400] = 101, 202
        self.assertEqual(outside(x), (303, 0))
        x[199], x[200] = x[200], 0
        self.assertEqual(outside(x), (303, 101))

    def test_gates(self):
        self.assertFalse(strong(8501, 8381))
        self.assertFalse(strong(9501, 8901))
        self.assertTrue(strong(9501, 8900))
        self.assertFalse(strong(9501, 8900, 1))
        for values in [(np.inf, 0), (10, -2), (9, np.nan), (120, 11, -1)]:
            with self.assertRaises(ValueError):
                strong(*values)
        for data in ([1, np.nan], [[1, 2]], [4]):
            with self.assertRaises(ValueError):
                outside(data, 1)

    def test_preserve_and_mask(self):
        level = {"rows": [7], "dev": 9501}
        base = {"original": [7], "dev": 9501, "model": {"dev": 8530}}
        self.assertIs(propose(None, None, level, base, [base])[0], base)
        base["model"]["dev"] = 8700
        alt = dict(base, model=None)
        self.assertIsNone(propose(None, None, level, base, [alt])[0]["model"])
        with self.assertRaises(ValueError):
            propose(None, None, level, base, [dict(alt, original=[6])])

    def test_protect_window_but_keep_threshold(self):
        level = {"rows": [1], "dev": 9501}
        chosen = {"original": [1], "dev": 9501, "model": {"dev": 8800}}
        rejected = dict(chosen, model=None)
        alternative = dict(chosen, model={"dev": 8600})
        locked, stats = propose(None, None, level, chosen, [alternative], protect_window=True)
        self.assertIs(locked, chosen)
        self.assertEqual(stats["preserved"], 1)
        boundary = dict(chosen, model={"dev": 8901})
        result, stats = propose(None, None, level, boundary, [rejected], protect_window=True)
        self.assertIsNone(result["model"])
        self.assertNotIn("preserved", stats)

    def test_confirmation_required(self):
        level = {"rows": [7], "dev": 9501}
        base = {"original": [7], "dev": 9501, "model": None}
        trial = dict(base, model={"dev": 8650})
        with (
            patch("pxrd.prototypes.window.Spectrum"),
            patch("pxrd.prototypes.window.improve", return_value=None),
            patch("pxrd.prototypes.window.setup"),
            patch("pxrd.prototypes.window.incumbent"),
            patch("pxrd.prototypes.window.evidence") as score,
        ):
            score.return_value = None
            self.assertIsNone(propose(None, None, level, base, [trial])[0]["model"])
            score.return_value = dict(new=8680, penalty=0)
            out, stats = propose(None, None, level, base, [trial])
            self.assertEqual(out["model"], trial["model"])
            self.assertEqual(stats["accepted"], 1)

    def test_two_disjoint_windows_against_brute_force(self):
        rng = np.random.default_rng(2512)
        for n in (2, 12, 41):
            x = rng.normal(size=n)
            for width in range(1, n // 2 + 1):
                bands = [sum(x[j : j + width]) for j in range(n - width + 1)]
                pairs = [u + v for i, u in enumerate(bands) for v in bands[i + width :]]
                target = sum(x) - max([0.0, *bands, *pairs])
                total, rest = outside(x, width, pair=True)
                self.assertAlmostEqual(total, sum(x))
                self.assertAlmostEqual(rest, target)
        with self.assertRaises(ValueError):
            outside([1, 2, 3], 2, pair=True)

    def test_two_spikes_do_not_suffice(self):
        evidence = np.zeros(8501)
        evidence[[440, 8000]] = 450
        self.assertEqual(outside(evidence)[1], 450)
        self.assertEqual(outside(evidence, pair=True)[1], 0)
        evidence[2010] = 50
        self.assertEqual(outside(evidence, pair=True)[1], 50)

    def test_spread_preserves_window_and_charges_complexity(self):
        level = {"rows": [7], "dev": 9501}
        base = {"original": [7], "dev": 9501, "model": {"dev": 8900}}
        self.assertIs(propose(None, None, level, base, [base], spread=True)[0], base)
        self.assertTrue(strong(9501, 9250, spread=True))
        self.assertFalse(strong(9501, 9250, 1, spread=True))
        self.assertFalse(strong(9501, 9250))
        self.assertFalse(strong(8610, 8495, spread=True))
