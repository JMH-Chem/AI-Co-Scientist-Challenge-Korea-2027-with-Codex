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
