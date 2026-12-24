"""Recovery of an anisotropic distortion from synthetic powder families."""

import importlib.util
import unittest
from types import SimpleNamespace

import numpy as np


@unittest.skipUnless(importlib.util.find_spec("pxrd_cpu"), "requires native scattering library")
class PeakAnchors(unittest.TestCase):
    def test_direct_reciprocal_convention(self):
        from pxrd.prototypes.anchor import deform

        cell = np.array([[4.0, 0.2, 0.0], [-0.5, 4.8, 0.0], [0, 0.1, 6.2]])
        tensor = np.array([[0.05, 0, -0.02], [0, -0.08, 0], [-0.02, 0, 0.04]])
        new = deform(cell, tensor)
        indices = np.array([[1, 1, 0], [1, 2, -1], [0, 0, 2]])
        before = indices @ np.linalg.inv(cell).T
        after = indices @ np.linalg.inv(new).T
        np.testing.assert_allclose(
            (after**2).sum(axis=1), (before * (before @ (np.eye(3) + tensor))).sum(axis=1)
        )
        with self.assertRaises(ValueError):
            deform(cell, -np.eye(3))

    def test_no_match_for_rank_one_or_missing_line(self):
        from pxrd.prototypes.anchor import seeds

        args = (np.array([0.1, 0.16, 0.22]), np.ones((3, 2)))
        self.assertFalse(seeds(*args, np.array([34.0, 48.0]), np.ones(2)).size)
        self.assertFalse(seeds(*args, np.array([33.0]), np.ones(1)).size)

    def test_oblique_powder_families(self):
        from pxrd.prototypes.anchor import detect, families, start
        from pxrd.refit.metric import Metric
        from pxrd.refit.profile import Shape, render

        # Three symmetry-independent strain directions. The first line is
        # duplicated with its Friedel twin, and a nuisance peak is present.
        basis = np.stack(
            (
                np.eye(3),
                np.diag([1.0, -1.0, 0]) / np.sqrt(2),
                np.diag([1.0, 1.0, -2.0]) / np.sqrt(6),
            )
        )
        rays = np.array(
            [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 2, 1], [0, 1, 1]], float
        )
        rays /= np.linalg.norm(rays, axis=1)[:, None]
        lines = np.column_stack(
            ([22, 22, 29, 36, 41, 48, 66], [0.5, 0.5, 0.92, 0.8, 0.7, 0.6, 0.54], rays)
        )
        metric = Metric(lines, basis)
        q, a, mass = families(metric)
        self.assertEqual(len(q), 6)
        self.assertEqual(a.shape, (6, 3))
        self.assertAlmostEqual(mass[0], 1.0)
        p = np.array([0.025, -0.052, 0.063])
        tensor = np.einsum("kij,k->ij", basis, p)
        peaks = np.vstack((metric.values(p), [61.12, 0.8]))
        for split in (False, True):
            h = Shape(split, 0.11)
            signal = render(peaks, h)
            observed = detect(SimpleNamespace(resid=signal, shape=h))
            fit = start(metric, *observed)
            np.testing.assert_allclose(fit, tensor, atol=0.001)

    def test_direct_support(self):
        from pxrd.prototypes.anchor import direct

        groups = {(8, 14): 11}
        self.assertEqual(list(direct([14, 8], groups)), [(11, None, None, 0.0)])
        self.assertFalse(list(direct([8], groups)))


if __name__ == "__main__":
    unittest.main()
