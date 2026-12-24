"""Tests for anonymous reciprocal lattice screening."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH


@unittest.skipUnless(importlib.util.find_spec("pxrd_lattice"), "compile the lattice extension")
class LatticeTest(unittest.TestCase):
    def test_allowed_positions_and_rotation(self):
        import pxrd_lattice

        from pxrd.lattice.index import Atlas, Builder

        cell = np.eye(3) * 4.8
        rot = np.array([[0.8, 0.6, 0], [-0.6, 0.8, 0], [0, 0, 1]])
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder) / "atlas"
            out = Builder(directory)
            out.add([cell, cell @ rot])
            out.add([cell[[1, 2, 0]], cell * 0])
            out.close()
            atlas = Atlas(directory)
            n = atlas.spans[0, 1]
            lines = np.frombuffer(atlas.data, dtype=[("bin", "<u2"), ("mult", "u1")])
            expected = 2 * np.degrees(np.arcsin(WAVELENGTH / (2 * 4.8)))
            self.assertLess(abs(lines[0]["bin"] / 500 + 5 - expected), 0.0011)
            np.testing.assert_array_equal(lines[:3]["mult"], [3, 6, 4])
            np.testing.assert_array_equal(lines[:n], lines[n : 2 * n])
            np.testing.assert_array_equal(lines[:n], lines[2 * n : 3 * n])
            signal = np.ones((42501, 4), "f")
            x = atlas.describe([0, 1, 2, 3], signal)
            self.assertTrue(np.isfinite(x).all())
            self.assertEqual(x[0, 0], n)
            self.assertEqual(x[3, 0], 0)
            with self.assertRaises(ValueError):
                pxrd_lattice.signals(atlas.data, np.array([[-1, 2]]), signal)

    def test_peaks(self):
        from pxrd.lattice.index import probes
        from pxrd.refit.profile import Shape, render

        for split in [True, False]:
            h = Shape(split, 0.11)
            y = 0.02 + render(np.array([[28.0, 1.0], [70.0, 0.8]]), h)
            x = probes(y, h, 800)
            self.assertEqual(x.shape, (42501, 4))
            for a in [28, 70]:
                j = (a - 5) * 500
                self.assertGreater(x[j, 1], x[j + 30, 1] * 2)
                self.assertGreater(x[j, 0], 20)
