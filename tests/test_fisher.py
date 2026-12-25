"""Constrained line-profile steps, including detector shifts and free positions."""

import unittest
from collections import Counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from pymatgen.core import Lattice, Structure

from pxrd.expand.precompute import init
from pxrd.prototypes import confirm, fisher
from pxrd.prototypes.sites import Coordinates
from pxrd.refit.flexible import ALPHA, Response
from pxrd.refit.texture import response


class SimultaneousTest(unittest.TestCase):
    def setUp(self):
        init()

    def test_detector_bounds(self):
        h = fisher.advance(Response(False, 0.12), np.ones(4) * 100)
        self.assertEqual(h, Response(False, 0.41, 0.48, ALPHA, 0.006))
        low = fisher.advance(Response(True, 0.12), np.full(4, -100.0))
        self.assertEqual(low, Response(True, 0.03, 0.1, 0.55, -0.006))

    def test_nontrivial_internal_coordinate_and_strains(self):
        host = Structure.from_spacegroup(
            136, Lattice.tetragonal(4.594, 2.959), ["Ti", "O"], [[0, 0, 0], [0.305, 0.305, 0]]
        )
        model = Coordinates.prepare(host)
        self.assertEqual(len(model.modes), 1)
        self.assertEqual(model.dimension, 3)
        target = np.array([0.18, -0.15, 0.75])
        self.assertIsNotNone(model.validated(target))
        shape = Response(True, 0.085, 0.28, 0.63, 0.001)
        signal = response(model.reflections(target), shape)
        y = signal / signal.max() + 0.025
        scan = confirm.setup(y, None)
        scan.counts = 15000
        result = fisher.refine(scan, model, (-1,), Response(True, 0.09))
        self.assertIsNotNone(result)
        p, fit, change = result
        self.assertGreater(change, 120)
        self.assertTrue(fit.active)
        self.assertTrue(model.within(p))
        self.assertIsNotNone(model.validated(p))
        np.testing.assert_allclose(p, target, atol=0.02)
        self.assertAlmostEqual(fit.shape.width, shape.width, delta=0.001)
        self.assertAlmostEqual(fit.shape.zero, shape.zero, delta=0.0002)
        # A fresh calculation must give the same design after any rejected step.
        np.testing.assert_allclose(
            scan.design(fit.rows, fit.shape)[0],
            response(model.reflections(p), fit.shape),
            atol=1e-10,
        )
        matrix, rhs = fisher.system(scan, model, p, fit)
        self.assertEqual(matrix.shape, (7, 7))
        np.testing.assert_allclose(matrix, matrix.T, atol=1e-9)
        self.assertGreater(np.linalg.eigvalsh(matrix).min(), 0)
        self.assertTrue(np.all(np.isfinite(rhs)))

    def test_blocked_amplitude_and_invalid_primary_row(self):
        bad = SimpleNamespace(active=True, rows=(3, -1))
        with self.assertRaisesRegex(ValueError, "generated-first"):
            fisher.system(None, None, None, bad)
        with self.assertRaisesRegex(ValueError, "generated-first"):
            fisher.system(None, None, None, SimpleNamespace(active=False))

    def test_fixed_internal_geometry_and_cache(self):
        model = Coordinates.prepare(Structure(Lattice.cubic(4.1), ["Ni"], [[0, 0, 0]]))
        self.assertEqual(len(model.modes), 0)
        x = np.array([0.25])
        true = Response(False, 0.16)
        y = response(model.reflections(x), true)
        scan = confirm.setup(0.02 + y / y.max(), None)
        scan.counts = 5000
        sentinel = object()
        scan.cache[4, 1.54] = sentinel
        p, fit, gain = fisher.refine(scan, model, (-1,), Response(False, 0.14))
        self.assertIs(scan.cache[4, 1.54], sentinel)
        self.assertGreater(gain, 120)
        self.assertTrue(fit.active)
        self.assertAlmostEqual(p[0], x[0], delta=0.02)

    def test_public_approval_alone_cannot_replace(self):
        model = dict(dev=8700.0, parents=(2,), elements=["O"], penalty=3.0)
        public = dict(original=[2, 3], dev=21000.0, model=None)
        base = dict(public, model=model)
        log = dict(levels=[{}, dict(rows=[2, 3], dev=21000.0)])
        data = dict(new=8700.0, old=21000.0, stressed=1000.0, outside=500.0, penalty=3.0)
        with (
            patch.object(fisher.confirm, "setup", return_value=object()),
            patch.object(fisher.confirm, "incumbent", return_value=object()),
            patch.object(fisher, "improve", return_value=model),
            patch.object(fisher.window, "evidence", side_effect=[data, None]),
        ):
            out, stats = fisher.select(
                None, None, log, base, log["levels"][1], public, [base], None, None, None, Counter()
            )
        self.assertIs(out, base)
        self.assertEqual(stats["adequate"], 1)
        self.assertEqual(stats["replaced"], 0)
