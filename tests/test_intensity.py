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
    def test_fraction_covariance(self):
        from pxrd.refit.support import evidence

        gram = np.array([[4000, 330], [330, 5000]])
        a = np.array([0.8, 0.02])
        result = evidence(a, gram)
        self.assertGreater(result[0], np.log(0.1))
        self.assertLess(result[0], -0.8)
        np.testing.assert_allclose(evidence(a * 10, gram / 100), result)
        np.testing.assert_allclose(evidence(a[::-1], gram[::-1, ::-1]), result)
        self.assertAlmostEqual(evidence(a, gram, 0.0)[0], 0)
        self.assertAlmostEqual(evidence([0.6, 0.4], gram)[0], 0)
        self.assertTrue(np.isfinite(evidence(a, np.ones((2, 2)))).all())
        self.assertEqual(evidence([0.2], np.ones((1, 1))).tolist(), [0, 0])
        with self.assertRaises(ValueError):
            evidence(a, np.diag([-1, 1]))

    def test_bounded_prior(self):
        from pxrd.refit.support import updated

        record = dict(groups=[[0, 1], [0, 2]], base=[0.0, -0.5], peers=[[0], [1]])
        pick = updated(record, np.array([[-0.8, 4.0], [0.0, 4.0]]))
        self.assertEqual(pick["support"], [0, 2])
        self.assertEqual(pick["jacobian"], [0, 1])
        record["base"][1] = -5.0
        pick = updated(record, np.array([[-2.3, 2.0], [0.0, 500.0]]))
        self.assertEqual(pick["amount"], [0, 1])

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
