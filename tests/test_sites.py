"""Symmetric atomic displacement tests without synthetic or development files."""

import importlib.util
import unittest

import numpy as np


@unittest.skipUnless(
    importlib.util.find_spec("pxrd_cpu") and importlib.util.find_spec("pxrd_response"),
    "requires the PXRD search environment",
)
class TestSites(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pxrd.expand.precompute import init

        init()

    def test_sites_and_translations(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.prototypes.sites import Coordinates, internal_basis

        salt = Structure.from_spacegroup(
            225, Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]]
        )
        m = Coordinates.prepare(salt)
        self.assertEqual(m.dimension, 1)
        self.assertEqual(m.symmetry, 225)
        self.assertEqual(len(m.modes), 0)
        generic = Structure(
            Lattice.from_parameters(4, 5, 6, 81, 97, 103),
            ["Mg", "Cu", "Cl"],
            [[0, 0, 0], [0.13, 0.23, 0.49], [0.72, 0.17, 0.32]],
        )
        m = Coordinates.prepare(generic)
        self.assertEqual(m.symmetry, 1)
        self.assertEqual(m.dimension, 12)
        np.testing.assert_allclose(m.modes.sum(axis=1), 0.0, atol=1.0e-10)
        with self.assertRaises(ValueError):
            internal_basis(
                np.eye(3),
                np.zeros((2, 3)),
                [12, 12],
                dict(rotations=[np.eye(3)], translations=[[0.0, 0.0, 0.0]]),
            )

    def test_wurtzite(self):
        from pymatgen.core import Lattice, Structure

        from pxrd.prototypes.sites import Coordinates, refine
        from pxrd.refit.fit import Scan
        from pxrd.refit.profile import Shape, render
        from pxrd.refit.strain import Conditional

        def zincite(u):
            return Structure.from_spacegroup(
                186,
                Lattice.hexagonal(3.25, 5.20),
                ["Zn", "O"],
                [[1 / 3, 2 / 3, 0], [1 / 3, 2 / 3, u]],
            )

        model = Coordinates.prepare(zincite(0.372))
        target = Coordinates.prepare(zincite(0.389))
        self.assertEqual((model.symmetry, len(model.modes), model.dimension), (186, 1, 3))
        self.assertIsNone(model.validated(np.array([20.0, 0.0, 0.0])))
        self.assertIsNone(model.validated(np.array([0.0, 0.0, 20.0])))
        h = Shape(True, 0.09)
        truth = target.reflections(np.zeros(3))
        parent = np.array([[24.82, 1.0], [45.1, 0.8], [71.2, 0.3]])
        y = 0.03 + render(parent, h) + 0.32 * render(truth, h)
        scan = Scan(y, None)
        scan.peaks[4] = parent
        scan.counts = 25000
        co = Conditional(scan, (4,), h)
        p, delta = refine(co, model)
        final = model.validated(p)
        self.assertIsNotNone(final)
        self.assertGreater(delta, 100.0)
        self.assertEqual(len(final), 4)
        fitted = model.reflections(p)
        np.testing.assert_allclose(fitted, truth, atol=0.0002)
        np.testing.assert_allclose(final.lattice.abc, [3.25, 3.25, 5.2], atol=0.0001)
        self.assertEqual(set(scan.peaks), {4})
