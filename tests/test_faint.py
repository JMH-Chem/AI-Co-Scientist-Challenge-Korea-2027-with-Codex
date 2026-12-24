"""Weak-phase stress inputs are built exclusively from public synthetic components."""

import importlib.util
import unittest
from unittest.mock import patch

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pymatgen"),
    "requires the public search environment",
)
class TestFaint(unittest.TestCase):
    def test_remix_uses_only_distinct_training_rows(self):
        from pxrd.refit.faint import remix

        groups = [[i] for i in range(24)]
        mix = remix(groups, np.random.default_rng(42))
        self.assertEqual(sorted(map(len, mix)), [2, 2, 3, 3, 3, 3, 4, 4])
        self.assertEqual(sorted(v for group in mix for v in group), list(range(24)))
        self.assertEqual(mix, remix(groups, np.random.default_rng(42)))
        with self.assertRaises(ValueError):
            remix(groups[:-1], np.random.default_rng(42))
        with self.assertRaises(ValueError):
            remix(groups[:-1] + [[1]], np.random.default_rng(42))

    def test_schedule(self):
        from pxrd.refit.faint import arrange

        rng = np.random.default_rng(11)
        result = arrange(list(range(100)), rng)
        self.assertEqual(sorted(len(r) for r in result), np.repeat([1, 2, 3, 4], 10).tolist())
        self.assertEqual(sorted(x for row in result for x in row), list(range(100)))
        with self.assertRaises(ValueError):
            arrange([1] * 10, rng)

    def test_single_and_two_weak(self):
        from pxrd.refit.faint import heights

        rng = np.random.default_rng(31)
        self.assertEqual(heights(1, rng).tolist(), [1.0])
        seen = set()
        for _ in range(60):
            a = heights(4, rng)
            self.assertGreaterEqual(a.min(), 0.006)
            self.assertLessEqual(a.min(), 0.12)
            self.assertEqual(a.max(), 1.0)
            seen.add(int(np.sum(a < 0.2)))
        self.assertEqual(seen, {1, 2})
        with self.assertRaises(ValueError):
            heights(5, rng)

    def test_simulator(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.refit import faint

        public = Structure(Lattice.cubic(4.05), ["Al"], [[0.0, 0.0, 0.0]])
        with (
            patch.object(faint, "connect", return_value=None),
            patch.object(faint, "get_structure", return_value=public),
        ):
            faint.initialize()
            for split in [False, True]:
                y = faint.component(2, 0.091, 0.26, split, 0.63, False, 0.0)
                self.assertAlmostEqual(y.max(), 1.0)
                self.assertEqual(len(y), 8501)
            y, key = faint.sample(((2077, 2), [0, 2]))
            y2, key2 = faint.sample(((2077, 2), [0, 2]))
            np.testing.assert_array_equal(y, y2)
            self.assertEqual(key, key2)
            _, hard = faint.faint_training(((2077, 2), [0, 2]))
            self.assertGreaterEqual(min(hard["height"]), 0.004)
            self.assertLessEqual(min(hard["height"]), 0.052)
            self.assertEqual(y.dtype, np.dtype("f"))
            self.assertEqual(y.max(), 1.0)
