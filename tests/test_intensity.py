"""Relative powder intensities, using only small constructed crystals."""

import importlib.util
import unittest

import numpy as np
from pymatgen.core import Lattice, Structure


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "build native PXRD extensions first",
)
class IntensityTest(unittest.TestCase):
    def test_bounded_simplex(self):
        from pxrd.refit.simplex import amplitudes

        rng = np.random.default_rng(17)
        for n in range(1, 5):
            samples = np.stack([amplitudes(n, rng) for _ in range(400)])
            np.testing.assert_allclose(samples.sum(axis=1), 1)
            self.assertGreaterEqual(samples.min(), 0.05)
            np.testing.assert_allclose(samples.mean(axis=0), 1 / n, atol=0.04)
        for n, floor in ((0, 0.0), (5, 0.05), (4, 0.25), (2, -0.01)):
            with self.assertRaises(ValueError):
                amplitudes(n, rng, floor)

    def test_supercell(self):
        from pxrd.expand.precompute import init
        from pxrd.refit.intensity import physical

        init()
        cell = Structure(
            Lattice.orthorhombic(4.83, 4.13, 5.21), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]]
        )

        def factors(s):
            return physical(
                bytes(s.atomic_numbers),
                np.asarray(s.frac_coords, dtype="<f8").tobytes(),
                np.asarray(s.lattice.matrix, dtype="<f8").tobytes(),
            )

        unit = factors(cell)
        self.assertTrue((unit > 0).all())
        np.testing.assert_allclose(factors(cell * [2, 1, 1]), unit, rtol=1e-9)
        np.testing.assert_allclose(factors(cell * [2, 2, 2]), unit, rtol=1e-9)

    def test_calibration(self):
        from pxrd.refit.intensity import SCALES, contrast, report

        rows = []
        for k in (2, 3, 4):
            unit = np.ones((k, len(SCALES)))
            unit[:, 3] = np.arange(1, k + 1)
            rows.append(contrast(0.18 * unit[:, 3], unit))
            a, _ = contrast(0.25 * unit[:, 3], 2 * unit)
            np.testing.assert_allclose(rows[-1][0], a, atol=1e-13)
        item = report(rows)["scales"]
        self.assertIsNone(item["height"]["slope"])
        self.assertAlmostEqual(item["mass"]["slope"], 1)
        self.assertAlmostEqual(item["mass"]["sd"], 0)
        self.assertEqual(item["mass"]["within_10"], 3)
        for u in ([[0]], [[-1.0]], [[np.inf]]):
            with self.assertRaises(ValueError):
                contrast([1], u)

    def test_selection(self):
        from pxrd.refit.intensity import shares, usable

        base = dict(rows=[0, 1], dev=8501, height=[1, 0.1], active=True, missing=0)
        self.assertTrue(usable(base))
        self.assertFalse(usable(dict(base, shifted=0)))
        self.assertFalse(usable(dict(base, dev=10000)))
        self.assertFalse(usable(dict(base, missing=1)))
        self.assertFalse(usable(dict(base, rows=[1])))
        summary = shares([base, dict(base, height=[1.91, 0.09])])
        self.assertEqual(summary["below_005"], 1)
        self.assertEqual(summary["mixtures"], 2)
